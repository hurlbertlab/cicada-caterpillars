# This script conducts analyses of how 1) caterpillar occurrence, and 
# 2) avian predation rate on clay caterpillars vary between sites
# and seasonal periods during a cicada year and in two subsequent
# years as a function of a site's cicada density index in the cicada year.


# =========================================================
# PACKAGES
# =========================================================

library(glmmTMB)
library(emmeans)   # Marginal means and contrasts
library(dplyr)     # Data manipulation
library(ggplot2)
library(patchwork)
library(scales)     # for percent_format

##################################################################
# Caterpillar Occurrence Analysis
##################################################################

# =========================================================
# SECTION 1: DATA PREPARATION
# =========================================================

# Caterpillars Count! raw data subsetted to the 5 NC sites and the years 2024-2026
dataset = read.csv('data/cc_cicada_analysis_data_2024-2026.csv')

# Cicada density index by site
cicadaLevels = read.csv("data/cicada_noise_by_site_on_day143.csv") %>%
  mutate(Name = case_when(site == "eno" ~ "Eno River State Park",
                          site == "jmill" ~ "Triangle Land Conservancy - Johnston Mill Nature Preserve",
                          site == "ncbg" ~ "NC Botanical Garden",
                          site == "unc" ~ "UNC Chapel Hill Campus",
                          site == "pridge" ~ "Prairie Ridge Ecostation")) %>%
  select(Name, cicadaIndex)

# NOTE: The "cicada period" is designated as between days 121-159 (i.e. thru June 7).
# See the cicada amplitude by week plot created in creating_cicada_output.r

dat = dataset %>%
  group_by(Name, ID, PlantFK, LocalDate, julianday, Year, ObservationMethod, WetLeaves, Group, sciName) %>%
  # we will include sawfly larvae in 'caterpillars' for our purposes
  summarize(occurrence = ifelse(sum(Quantity[Group == 'caterpillar' | (Group == 'bee' & Sawfly)], na.rm = T), 1, 0)) %>%
  filter(julianday %in% 121:212) %>% # May 1 to July 31
  mutate(Period = ifelse(julianday >= 121 & julianday < 160, "cicada", "post_cicada"),
         Site = factor(Name),
         Week = ceiling((julianday - 4)/7)) %>% 
  left_join(cicadaLevels, by = 'Name')
  

# Expected columns in dat:
#   occurrence          : integer 0/1 (caterpillar present/absent)
#   Year                : integer 2024, 2025, or 2026
#   Period              : character "cicada" or "post_cicada"
#   site_cicada_density : numeric, constant within site across all rows
#   Site                : site identifier, 5 levels
#   PlantFK              : branch code, unique within and across sites
#   Week                : integer calendar week of survey
#   ObservationMethod   : character "Visual" or "Beat sheet"

# ---------------------------------------------------------
# 1a. Year as factor with orthogonal planned contrasts
# ---------------------------------------------------------
dat$Year <- factor(dat$Year, levels = c("2024", "2025", "2026"))

# Two orthogonal contrasts:
#   cicada_vs_noncicada : 2024 vs. average of 2025 and 2026
#                         Primary test of cicada year effect
#   yr1_vs_yr2          : 2025 vs. 2026
#                         Tests for carry-over effects or year-to-year recovery

contrasts(dat$Year) <- cbind(
  cicada_vs_noncicada = c( 1.0, -0.5, -0.5),
  yr1_vs_yr2          = c( 0.0,  0.5, -0.5)
)

# Verify orthogonality: dot product of the two contrast vectors should be 0
cat("Contrast dot product (should be 0):",
    sum(c(1.0, -0.5, -0.5) * c(0.0, 0.5, -0.5)), "\n")

# ---------------------------------------------------------
# 1b. Period as factor with cicada period as reference level
# ---------------------------------------------------------
# With "cicada" as reference, the Period main effect and its interaction
# with Year contrasts represent the post-cicada vs. cicada-period difference,
# which is the comparison of primary interest.
dat$Period <- factor(dat$Period, levels = c("cicada", "post_cicada"))

# ---------------------------------------------------------
# 1c. Survey method as factor
# ---------------------------------------------------------
dat$ObservationMethod <- factor(dat$ObservationMethod, levels = c("Visual", "Beat sheet"))


# ---------------------------------------------------------
# 1d. Center continuous predictors
# ---------------------------------------------------------

# Center cicada density at its grand mean so that the main effect coefficient
# represents the effect at mean cicada density across sites, not at zero density.
# Do NOT scale (divide by SD) — the raw units of cicada density are interpretable.
# Compute mean across the 5 unique site cicada density values
# Each site contributes equally regardless of how many observations it has
site_cicada_values <- dat %>%
  distinct(Site, cicadaIndex) %>%
  pull(cicadaIndex)

cicada_center <- mean(site_cicada_values)

# Now center the variable
dat$cicadaIndex_c <- dat$cicadaIndex - cicada_center

# Center Week at its grand mean across the full season.
# This makes the model intercept interpretable as occurrence at the 
# mid-season average rather than at week zero.
week_center <- mean(unique(dat$Week))
dat$Week_c  <- dat$Week - week_center

# =========================================================
# SECTION 2: PRIMARY MODEL
# =========================================================

catOccMod <- glmmTMB(
  occurrence ~
    
    # --- Core inferential terms -------------------------------------------
  
  Year * Period +
    # Year contributes two terms via the planned contrasts set above:
    #   Yearcicada_vs_noncicada      : mean occurrence, cicada vs. non-cicada years
    #   Yearyr1_vs_yr2               : mean occurrence, year+1 vs. year+2
    # Period contributes one term:
    #   Periodpost_cicada            : post-cicada vs. cicada period, pooled across years
    # The interaction contributes two terms — these are the key hypothesis tests:
    #   Yearcicada_vs_noncicada:Periodpost_cicada  --- PRIMARY CICADA EFFECT TEST
    #     Does the magnitude of the cicada-to-post-cicada seasonal shift in
    #     caterpillar occurrence differ between the cicada year and the average
    #     of the two non-cicada years? A positive coefficient means caterpillar
    #     occurrence rose MORE from cicada to post-cicada period in 2024 than
    #     in non-cicada years, consistent with suppressed predation during the
    #     cicada period.
    #   Yearyr1_vs_yr2:Periodpost_cicada           --- CARRY-OVER EFFECT TEST
    #     Does the seasonal shift differ between year+1 and year+2?
    
    # --- Site-level dose-response ------------------------------------------
  
  Year * cicadaIndex_c +   # Does between-site variation in cicada density predict 
    # caterpillar occurrence does the magnitude of that effect differ between
    # the cicada year and the average of the two non-cicada years?
    # CAUTION: this effect is estimated from between-site variation at 5 sites
    # only. Confidence intervals will appear precise but should be interpreted
    # cautiously — see Section 3 and accompanying notes.
    
    # --- Nuisance / control terms ------------------------------------------
  
  Week_c +          # Linear within-season temporal trend. Captures residual
    # phenological change not already captured by Period.
    
    ObservationMethod +   # Systematic difference in caterpillar detection probability
    # between Visual and beat sheet methods. Expected direction:
    # beat sheet typically detects more caterpillars than Visual survey.
    
    # --- Random effects ----------------------------------------------------
  
  (1 | Site) +
    # Site-level random intercept. Accounts for between-site differences in
    # baseline caterpillar occurrence not captured by cicadaIndex_c.
    # IMPORTANT NOTE: estimated from only 5 groups. The variance component
    # will be imprecise. Singular fit (variance near zero) is possible and
    # should be reported transparently rather than treated as a model failure.
    # Its primary function here is to prevent pseudoreplication of the
    # cicadaIndex_c effect by ensuring branch-level observations within
    # a site are not treated as independent evidence about between-site
    # relationships.
    
    (1 | PlantFK),
  # Branch-level random intercept, effectively nested within site via the
  # unique PlantFK coding above. Captures consistent differences among
  # branches in caterpillar occurrence probability (e.g., due to host tree
  # species, canopy position). Well-supported: ~200-300 branches total,
  # each surveyed approximately 33 times (11 weeks x 3 years).
  
  data   = dat,
  family = binomial(link = "logit")
)

summary(catOccMod)

# =========================================================
# SECTION 3: MODEL DIAGNOSTICS
# =========================================================

# ---------------------------------------------------------
# 3a. Inspect variance components
# ---------------------------------------------------------
VarCorr(catOccMod)

# Key things to check:
# 1. Is the Site variance component very small (near zero)?
#    This means cicadaIndex_c and other fixed effects are accounting
#    for most between-site variation. Acceptable — report it.
# 2. Is the Branch variance component of reasonable magnitude?
#    Expect it to be positive and non-trivial given that branches
#    differ consistently in caterpillar-hosting quality.

# ---------------------------------------------------------
# 3b. Check residual temporal autocorrelation within branches
# ---------------------------------------------------------
# The branch random intercept absorbs stable between-branch differences
# but not week-to-week residual correlation. Check whether autocorrelation
# remains in residuals after model fitting.

dat$resid <- residuals(catOccMod, type = "response")

# Run ACF check for a sample of branch-year combinations
# Select branches from one site with complete weekly observations
acf_check <- dat %>%
  filter(
    Site    == levels(factor(dat$Site))[1],
    Year    == "2024",
    ObservationMethod == "Visual"             # one method at a time for clarity
  ) %>%
  arrange(PlantFK, Week)

# Plot ACF for the first branch as a representative diagnostic
example <- acf_check %>%
  filter(PlantFK == unique(acf_check$PlantFK)[1]) %>%
  arrange(Week)

if (nrow(example) >= 6) {
  acf(example$resid,
      main = "Residual ACF: example branch, 2024, Visual survey")
}
# If autocorrelation at lag 1 is substantial (|r| > ~0.2),
# consider the AR(1) extension in Section 5.

# Autocorrelation is very low |r| < 0.08 at lags > 0

# =========================================================
# SECTION 4: INTERPRETATION
# =========================================================

# ---------------------------------------------------------
# 4a. Primary test: read directly from model summary
# ---------------------------------------------------------
# In the summary(catOccMod) fixed effects table, look for:
#   Yearcicada_vs_noncicada:Periodpost_cicada
# This is the coefficient for the primary cicada effect.
# A positive value means caterpillar occurrence increased MORE from 
# cicada to post-cicada period in 2024 than in non-cicada years,
# consistent with cicada-mediated suppression of predation during
# the cicada period.

# ---------------------------------------------------------
# 4b. Marginal estimated probabilities by Year and Period
# ---------------------------------------------------------
emm_YP <- emmeans(catOccMod, ~ Period | Year, type = "response")
# type = "response" back-transforms log-odds to probability scale
print(emm_YP)

emm_df <- as.data.frame(emm_YP) %>%
  rename(predicted = prob,
         lower_95  = asymp.LCL,
         upper_95  = asymp.UCL) %>%
  mutate(
    Year   = factor(Year, levels = c("2024", "2025", "2026")),
    Period = factor(Period,
                    levels = c("cicada", "post_cicada"),
                    labels = c("Cicada\nperiod", "Post-cicada\nperiod"))
  )


# Period contrast (post_cicada vs. cicada odds ratio) within each year
# This shows the seasonal shift within each year separately
pairs(emm_YP, reverse = TRUE)
# In the cicada year (2024), if the odds ratio is substantially larger
# than in non-cicada years, this supports the cicada hypothesis.

# ---------------------------------------------------------
# 4c. Cicada density effect across years
# ---------------------------------------------------------
# To Visualize the cicadaIndex_c effect, generate predictions across
# the observed range of cicada densities
density_range <- data.frame(
  cicadaIndex_c = seq(
    min(dat$cicadaIndex_c),
    max(dat$cicadaIndex_c),
    length.out = 50
  ),
  Period        = factor("cicada",    levels = levels(dat$Period)),
  Year          = factor("2024",      levels = levels(dat$Year)),
  Week_c        = 0,
  ObservationMethod = factor("Visual",    levels = levels(dat$ObservationMethod))
)

density_range$predicted <- predict(catOccMod,
                                   newdata  = density_range,
                                   type     = "response",
                                   re.form  = NA)   # population-level prediction,
# ignoring random effects
# Plot predicted occurrence probability vs. cicada density
plot(predicted ~ cicadaIndex_c, data = density_range, type = "l",
     xlab = "Cicada density (centered)",
     ylab = "Predicted caterpillar occurrence probability",
     main = "Cicada density effect (cicada period, 2024, Visual survey)")


##################################################################
# Avian Predation Rate Analysis
##################################################################

# Read in clay caterpillar predation data
clayCatData = read.csv('data/clay_caterpillar_strikes_2024-2026.csv', header = T)

# Mean cicada index for centering
mean_cicada_across_sites = mean(cicadaLevels$cicadaIndex)

dat_clay = clayCatData %>%
  mutate(DeployDate = as.Date(DeployDate, format = "%m/%d/%Y"),
         CollectionDate = as.Date(CollectionDate, format = "%m/%d/%Y"),
         year = str_extract(DeployDate, "\\d+"),
         # Floor to Monday of the sampling week, then subtract 1 day to get Sunday.
         # A sampling bout occurs during a week Monday-Friday, with the average
         # collection date across sites occurring on a Wednesday.
         # Sunday represents the average midpoint of caterpillar deployment
         # and is chosen as the day of year to represent predation activity.
         collect_sunday = floor_date(CollectionDate, unit = "week", week_start = 1) - days(1),
         bout_doy = yday(collect_sunday),
         Period = ifelse(bout_doy >= 121 & bout_doy < 160, "cicada", "post_cicada"),
         
  ) %>%
  
  # Assign sequential bout numbers within each year
  group_by(year) %>%
  mutate(
    # dense_rank correctly assigns the same bout number to all observations
    # sharing the same collect_sunday within a year, which is all sites
    # visited during the same sampling week
    Bout = dense_rank(collect_sunday)
  ) %>%
  ungroup() %>%
  left_join(cicadaLevels, by = 'Name') %>%
  # center cicada index values
  mutate(cicadaIndex_c = cicadaIndex - mean_cicada_across_sites) %>%
  # remove clay caterpillar rows for clay caterpillars that were never re-found
  filter(Not.Found == 0)

# Center the bout_doy
bout_doy_center <- dat_clay %>%
  distinct(year, Bout, bout_doy) %>%
  pull(bout_doy) %>%
  mean()

cat("Bout doy centering value (Sunday-based):", round(bout_doy_center, 1), "\n")

dat_clay$bout_doy_c = dat_clay$bout_doy - bout_doy_center



# ---------------------------------------------------------
# Factor coding — Year and Period
# ---------------------------------------------------------
dat_clay$Year <- factor(dat_clay$year,
                        levels = c("2024", "2025", "2026"))

contrasts(dat_clay$Year) <- cbind(
  cicada_vs_noncicada = c( 1.0, -0.5, -0.5),
  yr1_vs_yr2          = c( 0.0,  0.5, -0.5)
)

dat_clay$Period <- factor(dat_clay$Period)

# Check observations per branch — should be up to 12 (4 bouts × 3 years)
# Fewer than 12 indicates missing bouts or not-found exclusions
branch_obs <- dat_clay %>%
  group_by(Code) %>%
  summarise(n_obs = n(), .groups = "drop")

cat("Observations per branch:\n")
print(summary(branch_obs$n_obs))

# At one site (UNC), 20 of 30 branch codes were consistent across all three years; the remaining 10 were sampled in 2024 and 2025 only, and a different 10 in 2026 only, with replacement branches on similar tree species. All unique codes were treated as distinct units in the branch random effect.


# ---------------------------------------------------------
# Bout_ID: unique site × year × period combination
# ---------------------------------------------------------
dat_clay$Bout_ID <- interaction(dat_clay$Name,
                                dat_clay$year,
                                dat_clay$Period,
                                drop = TRUE)

cat("Number of bouts:", nlevels(dat_clay$Bout_ID), "\n")
# Expected: 30 (5 sites × 3 years × 2 periods)

dat_clay %>%
  group_by(Bout_ID) %>%
  summarise(n = n(), .groups = "drop") %>%
  pull(n) %>%
  summary()

# ---------------------------------------------------------
# Total strike events
# ---------------------------------------------------------
cat("Total bird strikes:", sum(dat_clay$Bird), "\n")
cat("Total observations:", nrow(dat_clay), "\n")
cat("Overall strike rate:",
    round(mean(dat_clay$Bird) * 100, 1), "%\n")

dat_clay %>%
  group_by(year, Period) %>%
  summarise(
    n_deployed = n(),
    n_strikes  = sum(Bird),
    rate       = round(mean(Bird) * 100, 1),
    .groups    = "drop"
  ) %>%
  print()

# =======================================================================================
# Compare 3 models of varying complexity
#
# avianPredMod1 includes random effects of Site(Name) and BoutID and a linear effect of
#               the seasonal bout day of year (bout_doy)
# avianPredMod1 includes random effect of Site(Name) and linear effect of seasonal bout_doy
#
# avianPredMod3 includes random effect of Site(Name) and no term for bout_doy
# =======================================================================================

avianPredMod1 <- glmmTMB(
  Bird ~
    
    Year * Period +
    # Primary temporal inference.
    # Key term: Yearcicada_vs_noncicada:Periodpost_cicada
    # Tests whether the seasonal shift in bird strike rate from
    # cicada to post-cicada period is larger or smaller in 2024
    # than in non-cicada years.
    # Predicted direction under trophic cascade hypothesis:
    # bird strike rate should be suppressed during the cicada
    # period in 2024 relative to baseline, then recover once
    # cicadas disappear. This would produce a LARGER
    # post-cicada vs. cicada increase in 2024 than in
    # non-cicada years — a POSITIVE interaction coefficient.
    # Note: this is the most confounded comparison due to the
    # seasonal increase in foraging intensity during chick-rearing,
    # which would independently drive a post-cicada increase.
    # Non-cicada years provide the empirical baseline for this
    # natural increase, making the interaction the appropriate
    # test rather than the main Period effect.
    
    Year * cicadaIndex_c +
    # Dose-response inference.
    # Key term: Yearcicada_vs_noncicada:cicadaIndex_c
    # Tests whether the between-year difference in bird strike
    # rate scales with site-level cicada density.
    # Predicted direction: NEGATIVE.
    # Sites with higher cicada density should show relatively
    # LOWER bird strike rates in 2024 compared to non-cicada
    # years, as birds switch attention to the abundant cicada
    # resource. This is the least confounded of the three
    # inferential lenses (between-site comparison at the same
    # calendar time) and therefore the most interpretable.
    #
    # CRITICAL SIGN CHECK with caterpillar occurrence model:
    # If Yearcicada_vs_noncicada:cicadaIndex_c is NEGATIVE here
    # and was POSITIVE in the caterpillar occurrence model (m1),
    # the two results are mechanistically coherent:
    # more cicadas → fewer bird strikes → more caterpillars.
    
    bout_doy_c +
    # Linear temporal trend across the 4 bouts.
    # Accounts for residual within-season variation in bird
    # strike rate not captured by the Period step change.
    # With only 4 time points this term is modest — AIC
    # comparison with avianPredMod2 (below) determines whether
    # it adds meaningful explanatory power.
    
    (1 | Name) +
    # Site-level random intercept.
    # Prevents pseudoreplication of the cicadaIndex_c effect.
    # Estimated from 5 groups — imprecise but necessary.
    # Singular fit should be reported transparently.
    
    (1 | Bout_ID),
  # Bout-level random intercept (site × year × period).
  # Captures within-bout clustering: clay caterpillars deployed
  # together share the same local bird community, weather
  # conditions, and potential for repeat visits by active
  # individual birds. More relevant than branch-level clustering
  # given ~1.6 expected strikes per branch across all visits.
  # Note: Bout_ID is nested within Site by construction,
  # so these two random effects form an implicit hierarchy.
  
  data   = dat_clay,
  family = binomial(link = "logit")
)

summary(avianPredMod1)
VarCorr(avianPredMod1)


# ---------------------------------------------------------
# Compare with site-only random effect model
# ---------------------------------------------------------
# With only 30 bouts, the bout variance component may also
# be near zero. If so, the simplest defensible model has
# only the site random intercept.

avianPredMod2 <- glmmTMB(
  Bird ~
    Year * Period +
    Year * cicadaIndex_c +
    bout_doy_c +
    (1 | Name),
  data   = dat_clay,
  family = binomial(link = "logit")
)

AIC(avianPredMod2, avianPredMod1)
VarCorr(avianPredMod2)

# df      AIC
# avianPredMod2 11 1573.433
# avianPredMod1 12 1575.028

# Adding Bout_ID random effect does not add much, preferred (equivalent) model is the simpler avianPredMod2.

# =========================================================
# COMPARISON WITH MODEL OMITTING bout_doy_c
# =========================================================
avianPredMod3 <- glmmTMB(
  Bird ~
    Year * Period +
    Year * cicadaIndex_c +
    (1 | Name),
  data   = dat_clay,
  family = binomial(link = "logit")
)

AIC(avianPredMod2, avianPredMod3)

#          df      AIC
# avianPredMod2  11 1573.433
# avianPredMod3 10 1571.679

# Removing bout_doy_c decreases AIC by 1.75. Again the direction favors the simpler model. The binary Period variable is capturing all the meaningful temporal variation in strike rate across the season — the additional linear trend within periods adds noise rather than signal with only 4 time points.


#####################################################################
# Figures
#####################################################################

# Underlying caterpillar phenology patterns across the 5 sites
# ---------------------------------------------------------
# Visual encoding scheme
#
# The goal is redundant encoding: 2024 differs from
# 2025/2026 in color, line weight, AND line type, so
# the distinction survives greyscale printing and
# readers with color vision deficiency.
#
# 2024: vivid red-orange, thick, solid
# 2025: muted steel blue, thin, solid   } similar to
# 2026: lighter steel blue, thin, dashed } each other
#
# Color distance between 2025 and 2026 is intentionally
# small. Color distance between 2024 and both non-cicada
# years is large — warm vs. cool, vivid vs. muted.
# ---------------------------------------------------------

year_colors  <- c("2024" = "#CC3311",
                      "2025" = "#5B8DA8",
                      "2026" = "#5B8DD8")

year_labels  <- c("2024" = "2024 (cicada year)",
                      "2025" = "2025 (year +1)",
                      "2026" = "2026 (year +2)")

year_linewidths  <- c("2024" = 1.5, "2025" = 0.9, "2026" = 0.9)
year_linetypes   <- c("2024" = "solid", "2025" = "solid",  "2026" = "dashed")
year_pointsizes  <- c("2024" = 2.3,    "2025" = 1.8,       "2026" = 1.8)

# ---------------------------------------------------------
# Weekly observed occurrence rates
# Averaged across all branches and both survey methods
# within each Site × Year × Week combination.
#
# Note: beat sheet surveys show systematically lower
# detection rates than visual surveys (model coefficient
# -0.33). Averaging across methods is acceptable for
# visualizing seasonal patterns since the method effect
# is a fixed offset that does not distort curve shape.
# To restrict to visual surveys only, add:
#   filter(ObservationMethod == "Visual")
# before the group_by.
# ---------------------------------------------------------

weekly_occ <- dat %>%
  group_by(Site, Year, julianday) %>%
  summarise(
    mean_occ = mean(occurrence),
    n_obs    = n(),
    .groups  = "drop"
  ) %>%
  mutate(
    # Factor levels: 2025 and 2026 drawn first, 2024 drawn
    # last so it sits on top where lines overlap
    Year = factor(Year, levels = c("2025", "2026", "2024")),
    Site = factor(Site)
  ) %>%
  filter(n_obs > 40#,
         #Site != "UNC Chapel Hill Campus"   #optional to focus on 4 panels
         ) # filter out some days with just a few random surveys

# ---------------------------------------------------------
# Cicada period bounds for background shading
#
# Derived from the Period variable in dat so the shaded
# window reflects your actual data coding.
# The same shaded region is applied to all five panels:
# in 2024 it marks when cicadas were present; in 2025
# and 2026 it marks the equivalent seasonal window for
# visual comparison.
# ---------------------------------------------------------

cicadaWeekBegin = 18
cicadaWeekEnd = 22

cicadaDayBegin = 121
cicadaDayEnd = 160

# ---------------------------------------------------------
# Optional: abbreviated site labels
#
# Long site names will be wrapped by label_wrap_gen()
# below, but if you want custom short labels, define
# them here as a named vector matching levels(weekly_occ$Site)
#
site_short <- c(
   "Triangle Land Conservancy - Johnston Mill Nature Preserve" = "Johnston Mill",
   "UNC Chapel Hill Campus" = "UNC Chapel Hill",
   "Eno River State Park" = "Eno River State Park",
   "NC Botanical Garden" = "NC Botanical Garden",
   "Prairie Ridge Ecostation" = "Prairie Ridge Ecostation"
)
# Then replace labeller = label_wrap_gen(width = 28) with
# labeller = labeller(Site = site_short)
# ---------------------------------------------------------

common_ymax <- max(weekly_occ$mean_occ, na.rm = TRUE)

# Use a non-leap reference year to convert month/day to day-of-year
tick_dates <- seq(
  as.Date("2025-01-01"),
  as.Date("2025-12-31"),
  by = "day"
)

# x-axis date tick labels: Keep the 1st and 15th of each month
tick_dates <- tick_dates[
  as.integer(format(tick_dates, "%d")) %in% c(1, 15)
]

tick_breaks <- as.integer(format(tick_dates, "%j"))
tick_labels <- paste0(
  format(tick_dates, "%b"),
  "-",
  as.integer(format(tick_dates, "%d"))
)

# Cicada period / Post-cicada period distinction
period_levels <- c("Cicada period", "Post-cicada period")

cicada_rect <- data.frame(
  xmin   = cicadaDayBegin,
  xmax   = cicadaDayEnd,
  ymin   = -Inf,
  ymax   = Inf,
  period = factor("Cicada period", levels = period_levels)
)


# Plot
fig_weekly <- ggplot(
  weekly_occ,
  aes(x     = julianday,
      y     = mean_occ,
      color = Year,
      group = Year)
) +
  
  # Cicada period background shading
  # annotate() applies identically to all facets
  geom_rect(
    data = cicada_rect,
    aes(
      xmin = xmin, xmax = xmax,
      ymin = ymin, ymax = ymax,
      fill = period
    ),
    inherit.aes = FALSE,
    alpha = 0.65,
    color = NA
  ) +
  
  # Lines — linewidth and linetype vary by year
  geom_line(aes(linewidth = Year,
                linetype  = Year)) +
  
  # Points — size varies by year
  geom_point(aes(size = Year)) +
  
  # -------------------------------------------------------
# Scales
# -------------------------------------------------------

scale_color_manual(
  values = year_colors,
  labels = year_labels,
  # Reorder labels to match desired legend order 2024, 2025, 2026
  # even though factor levels are ordered for drawing
  breaks = c("2024", "2025", "2026"),
  name   = NULL
) +
  scale_linewidth_manual(
    values = year_linewidths,
    guide  = "none"
  ) +
  scale_linetype_manual(
    values = year_linetypes,
    guide  = "none"
  ) +
  scale_size_manual(
    values = year_pointsizes,
    guide  = "none"
  ) +
  facet_wrap(
    ~ Site,
    ncol     = 2,
    scales   = "free_y",
    labeller = labeller(Site = site_short)
  ) +
  
  ggh4x::facetted_pos_scales(
    y = list(
      Site != "UNC Chapel Hill Campus" ~ scale_y_continuous(
        labels = percent_format(accuracy = 1),
        limits = c(0, common_ymax),
        expand = expansion(mult = c(0, 0.06))
      ),
      Site == "UNC Chapel Hill Campus" ~ scale_y_continuous(
        labels = percent_format(accuracy = 1),
        limits = c(0, 0.05),
        breaks = seq(0, 0.05, by = 0.01),
        expand = expansion(mult = c(0, 0))
      )
    )
  ) +
  scale_x_continuous(
    breaks = tick_breaks,
    labels = tick_labels
  ) +
  
  scale_fill_manual(
    name   = NULL,
    values = c(
      "Cicada period"      = "gray85",
      "Post-cicada period" = "white"
    ),
    breaks = period_levels,
    limits = period_levels,
    drop   = FALSE
  ) +
  
# -------------------------------------------------------
# Labels
# -------------------------------------------------------

labs(
  x       = "Date",
  y       = "Caterpillar occurrence probability",
  #caption = paste0(
  #  "Shaded region: cicada period (mid-May to early June).\n",
  #  "Dashed vertical line marks end of cicada period.\n",
  #  "Points and lines show observed weekly means averaged ",
  #  "across branches and survey methods."
  #)
) +
  
# -------------------------------------------------------
# Theme
# -------------------------------------------------------

theme_bw(base_size = 11) +
  theme(
    panel.grid.minor  = element_blank(),
    panel.grid.major  = element_line(linewidth = 0.3,
                                     color     = "grey88"),
    legend.position          = "inside",
    legend.position.inside    = c(0.75, 0.12),
    legend.justification.inside = c(0.5, 0.5),
    legend.background        = element_rect(fill = "white", color = "grey70"),
    legend.direction  = "vertical",
    legend.key.width  = unit(1.8, "cm"),
    legend.text       = element_text(size = 10),
    strip.background  = element_rect(fill  = "grey95",
                                     color = "grey70"),
    strip.text        = element_text(size = 9, face = "bold"),
    plot.caption      = element_text(size  = 8,
                                     color = "grey45",
                                     hjust = 0)
  ) +
  
  # -------------------------------------------------------
# Legend: single color legend with overridden aesthetics
# so each key swatch shows the correct line weight,
# line type, and point size for that year
# -------------------------------------------------------

guides(
  color = guide_legend(
    ncol       = 1,
    direction  = "vertical",
    override.aes = list(
      linewidth = c(1.5, 0.7, 0.7),
      linetype  = c("solid", "solid", "dashed"),
      size      = c(2.3, 1.3, 1.3)
    )
  ),
  fill = guide_legend(
    ncol = 1,
    direction = "vertical",
    order = 2,
    override.aes = list(
      alpha  = c(0.65, 1),
      colour = c(NA, "grey50")
    )
  )
)

fig_weekly

# ---------------------------------------------------------
# Save
# Height 9 inches accommodates 3 rows of panels plus
# x-axis label and bottom legend comfortably.
# Increase height to 10 if site name wrapping adds lines.
# ---------------------------------------------------------

ggsave(
  "figures/FigureS2_weekly_caterpillar_occurrence_by_site.pdf",
  fig_weekly,
  width  = 7.5,
  height = 9.0,
  units  = "in"
)


# -------------------------------------------------------
# Figure 3 - Avian predation on clay caterpillars
# -------------------------------------------------------

# --- Bird strike model ---
site_means_bird <- dat_clay %>%
  filter(Period == "cicada") %>%
  group_by(Name, Year) %>%
  summarise(
    mean_strike         = mean(Bird),
    cicada_density_orig = first(cicadaIndex_c) + cicada_center,
    .groups = "drop"
  )

site_period_bird <- dat_clay %>%
  group_by(Name, Year, Period) %>%
  summarise(
    mean_strike = mean(Bird),
    .groups     = "drop"
  ) %>%
  mutate(
    Period_label = factor(
      Period,
      levels = c("cicada", "post_cicada"),
      labels = c("Cicada\nperiod", "Post-cicada\nperiod")
    ),
    Year = factor(Year, levels = c("2024", "2025", "2026"))
  )

# Prediction grid for avian strike rate
grid_bird_dens <- expand.grid(
  cicadaIndex_c = cicada_seq,
  Year          = factor(c("2024", "2025", "2026"),
                         levels = levels(dat_clay$Year)),
  Period        = factor("cicada",
                         levels = levels(dat_clay$Period))
)
contrasts(grid_bird_dens$Year) <- contrasts(dat_clay$Year)

preds_bird_dens <- predict(avianPredMod3,
                           newdata = grid_bird_dens,
                           type    = "link",
                           se.fit  = TRUE,
                           re.form = NA)

grid_bird_dens <- grid_bird_dens %>%
  mutate(
    predicted           = plogis(preds_bird_dens$fit),
    lower_95            = plogis(preds_bird_dens$fit - 1.96 * preds_bird_dens$se.fit),
    upper_95            = plogis(preds_bird_dens$fit + 1.96 * preds_bird_dens$se.fit),
    cicada_density_orig = cicadaIndex_c + cicada_center
  )

# Marginal effects
emm_bird_YP <- emmeans(avianPredMod3,
                       specs = ~ Period | Year,
                       type  = "response",
                       at    = list(cicadaIndex_c = 0))

emm_bird_df <- as.data.frame(emm_bird_YP) %>%
  rename(predicted = prob,
         lower_95  = asymp.LCL,
         upper_95  = asymp.UCL) %>%
  mutate(
    Period_label = factor(
      Period,
      levels = c("cicada", "post_cicada"),
      labels = c("Cicada\nperiod", "Post-cicada\nperiod")
    ),
    Year = factor(Year, levels = c("2024", "2025", "2026"))
  )

# Base theme applied to all panels
# Legend position controlled at combination stage
theme_fig <- theme_bw(base_size = 28) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 11, face = "bold")
  )

year_guide <- guides(
  color = guide_legend(
    override.aes = list(linewidth = 2, size = 4, shape = 19)
  )
)

# panel 3a
p3a <- ggplot(grid_bird_dens,
             aes(x = cicada_density_orig, y = predicted,
                 color = Year, fill = Year)) +
  geom_ribbon(
    aes(ymin = lower_95, ymax = upper_95),
    alpha = 0.15, color = NA,
    show.legend = FALSE
  ) +
  geom_line(linewidth = 2.0) +
  geom_point(
    data = site_means_bird,
    aes(x = cicada_density_orig, y = mean_strike),
    size = 4, shape = 19
  ) +
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_fill_manual( values = year_colors, labels = year_labels,
                     guide  = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, NA)) +
  labs(
    x     = "Site cicada index",
    y     = "Bird strike probability",
    color = NULL
  ) + 
  theme_fig +
  theme(
    axis.title.x = element_text(
      margin = margin(t = -20, unit = "pt")
    )
  ) +
  year_guide


# panel 3b
p3b <- ggplot(emm_bird_df,
             aes(x     = Period_label,
                 y     = predicted,
                 color = Year,
                 group = Year)) +
  geom_errorbar(
    aes(ymin = lower_95, ymax = upper_95),
    width = 0.08,
    position = position_dodge(width = 0.25),
    show.legend = FALSE
  ) +
  geom_line(position = position_dodge(width = 0.25),
            linewidth = 2) +
  geom_point(size     = 4,
             position = position_dodge(width = 0.25)) +
  geom_point(
    data = site_period_bird,
    aes(x = Period_label, y = mean_strike, color = Year),
    size = 1.5,
    alpha = 0.5,
    shape = 1,
    position = position_dodge(width = 0.25),
    show.legend = FALSE
  ) +
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, NA)) +
  labs(
    x     = NULL,
    y     = "Bird strike probability",
    color = NULL) + 
  theme_fig +
  # Match Figure 4's Period tick-label styling
  theme(axis.text.x = element_text(size = 28, colour = "black")) + 
  year_guide


combined3 <- (p3a + p3b) +
  plot_layout(
    ncol = 2,
    widths = c(1.1, 0.9),
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(face = "bold"))
  )

fig3 <- combined3 &
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 24)
  )

ggsave(
  "figures/Figure3_clay_cat_strikes.png",
  plot   = fig3,
  dpi    = 300,
  height = 7,
  width  = 14,
  units  = "in"
)


# -------------------------------------------------------
# Figure 4
# -------------------------------------------------------

# Site-level observed occurrence means for data overlay
# -------------------------------------------------------
# These are the raw observed proportions — useful for showing the
# actual data behind the model predictions. With 5 sites they are
# few enough to plot individually without overloading the figure.

site_year_means <- dat %>%
  group_by(Site, Year) %>%
  summarise(
    mean_occurrence   = mean(occurrence),
    cicadaIndex_c     = first(cicadaIndex_c),   # constant within site
    .groups = "drop"
  )

site_year_period_means <- dat %>%
  group_by(Site, Year, Period) %>%
  summarise(
    mean_occurrence   = mean(occurrence),
    cicadaIndex_c     = first(cicadaIndex_c),
    .groups = "drop"
  )

# Recover original (uncentered) cicada density scale for axis labeling
# attr() retrieves the centering value stored by scale()
cicada_center <- mean(dat$cicadaIndex, na.rm = TRUE)
dat$cicadaIndex_c <- dat$cicadaIndex - cicada_center

site_year_means$cicada_density_orig        <- site_year_means$cicadaIndex_c        + cicada_center
site_year_period_means$cicada_density_orig <- site_year_period_means$cicadaIndex_c + cicada_center


# -------------------------------------------------------
# Generate prediction grid across cicada density range
# Fixed at: cicada period, mean week, visual survey method
# Population-level (re.form = NA ignores random effects)
# -------------------------------------------------------

cicada_seq <- seq(min(dat$cicadaIndex_c),
                  max(dat$cicadaIndex_c),
                  length.out = 100)

pred_grid <- expand.grid(
  cicadaIndex_c     = cicada_seq,
  Year              = factor(c("2024", "2025", "2026"),
                             levels = levels(dat$Year)),
  Period            = factor("cicada", levels = levels(dat$Period)),
  Week_c            = 0,
  ObservationMethod = factor("Visual", levels = levels(dat$ObservationMethod))
)

# CRITICAL: prediction grid must carry the same contrast structure
# as the fitted model, otherwise predictions will be wrong
contrasts(pred_grid$Year) <- contrasts(dat$Year)

# Predict on link scale, then transform manually so CIs are
# computed on log-odds scale before back-transforming —
# this ensures CIs are bounded within [0,1]
preds <- predict(catOccMod,
                 newdata  = pred_grid,
                 type     = "link",
                 se.fit   = TRUE,
                 re.form  = NA)

pred_grid <- pred_grid %>%
  mutate(
    fit                  = preds$fit,
    se                   = preds$se.fit,
    lower_95             = plogis(fit - 1.96 * se),
    upper_95             = plogis(fit + 1.96 * se),
    predicted            = plogis(fit),
    cicada_density_orig  = cicadaIndex_c + cicada_center
  )


# Figure 4 plot
p4a <- ggplot(pred_grid,
             aes(x     = cicada_density_orig,
                 y     = predicted,
                 color = Year,
                 fill  = Year)) +
  
  # Confidence ribbons — kept semi-transparent; their width honestly
  # communicates the uncertainty in a relationship from 5 sites
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95),
              alpha = 0.15, color = NA, show.legend = FALSE) +
  
  # Prediction lines
  geom_line(
    linewidth = 2.0) + 
  
  # Redraw 2024 last so it appears on top
  geom_line(
    data = dplyr::filter(pred_grid, as.character(Year) == "2024"),
    linewidth = 2,
    show.legend = FALSE
  ) +
  
  # Observed site-year means overlaid as points
  # With 5 sites these are legible and add transparency about the
  # raw data structure underlying the model
  geom_point(data  = site_year_means,
             aes(x = cicada_density_orig,
                 y = mean_occurrence,
                 color = Year),
             size  = 4,
             shape = 19) +
  
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_fill_manual( values = year_colors, labels = year_labels,
                     guide  = "none") +
  
  labs(
    x        = "Site cicada index",
    y        = "Caterpillar occurrence",
    color    = NULL
    #caption  = "Lines: model predictions (cicada period, visual survey, mean week)\nPoints: observed site means"
  ) +
  
  coord_cartesian(ylim = c(0, 0.13)) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  theme_bw(base_size = 28) +
  theme(
    legend.position = "bottom",
    legend.text      = element_text(size = 16),
    axis.title.x     = element_text(margin = margin(t = -20, unit = "pt"))
  )

p4a




# Observed site-period-year means for overlay
# Recode Period labels to match emmeans output
site_year_period_plot <- site_year_period_means %>%
  mutate(
    Period_label = factor(Period,
                          levels = c("cicada", "post_cicada"),
                          labels = c("Cicada\nperiod", "Post-cicada\nperiod"))
  )

p4b <- ggplot(emm_df,
             aes(x     = Period,
                 y     = predicted,
                 color = Year,
                 group = Year)) +
  
  # Confidence intervals
  geom_errorbar(aes(ymin = lower_95, ymax = upper_95),
                width    = 0.3,
                position = position_dodge(width = 0.15),
                show.legend = FALSE) +
  
  # Connecting lines
  geom_line(position = position_dodge(width = 0.15),
            linewidth = 2) +
  
  # Marginal mean points
  geom_point(size     = 4,
             position = position_dodge(width = 0.15)) +
  
  # Observed site means overlaid as smaller, semi-transparent points
  # Jittered slightly to avoid overplotting across sites
  geom_point(data  = site_year_period_plot,
             aes(x = Period_label,
                 y = mean_occurrence,
                 color = Year),
             size     = 1.8,
             alpha    = 0.5,
             shape    = 1,          # open circles distinguish from model estimates
             position = position_dodge(width = 0.15),
             show.legend = FALSE) +
  
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  labs(
    x       = NULL,
    y       = "Caterpillar occurrence",
    color   = NULL,
    #caption = "Filled points and lines: model marginal means at mean cicada density\nOpen points: observed site means"
  ) +
  
  theme_bw(base_size = 28) +
  theme(legend.position = "bottom",
        legend.text      = element_text(size = 10),
        axis.text.x = element_text(size = 28, color = 'black'))

p4b


year_guide <- guides(
  color = guide_legend(
    override.aes = list(
      linewidth = 2,
      size = 4,
      shape = 19
    )
  )
)

p4a <- p4a + year_guide
p4b <- p4b + year_guide

# -------------------------------------------------------
# Combine Option 1 (cicada density x Year) and Option 3
# (Year x Period) into a single manuscript-ready figure.
# Shared legend extracted and placed at bottom.
# -------------------------------------------------------

combined <- (p4a + p4b) +
  plot_layout(
    ncol = 2,
    widths = c(1.1, 0.9),
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(face = "bold"))
  )

fig4 <- combined &
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 24)
  )

ggsave(
  "figures/Figure4_caterpillar_occurrence.png",
  plot   = fig4,
  dpi    = 300,
  height = 7,
  width  = 14,
  units  = "in"
)



# Figure 5 - Long-term trends in caterpillar occurrence

# sitedata is filtered from the raw Caterpillars Count data as follows:
# --filtered to 5 focal sites
# --from Year 2015 on
# --surveys conducted between 1-May and 30-July each year

# sitedata = fullDataset %>% filter(Name %in% c('UNC Chapel Hill Campus', 'Prairie Ridge Ecostation', 'NC Botanical Garden', 'Triangle Land Conservancy - Johnston Mill Nature Preserve', 'Eno River State Park'), Year > 2014, julianday > 120, julianday < 213) %>% select(ID, PlantFK, LocalDate, julianday, julianweek, Year, ObservationMethod, arthID, Group, Length, Quantity, Name)

sitedata = read.csv('data/long-term-CC-data-5sites.csv')

catOccByYear = sitedata %>%
  group_by(Name, Year) %>%
  summarize(nSurvs = n_distinct(ID),
            nSurvsWithCat = n_distinct(ID[Group == 'caterpillar']),
            pctCat = 100*nSurvsWithCat/nSurvs,
            .groups = "drop"
  ) %>%
  mutate(Year_num = as.numeric(as.character(Year)))

fig5 <- ggplot(
  catOccByYear,
  aes(
    x      = Year_num,
    y      = pctCat,
    color  = Name,
    group  = Name
  )
) +
  annotate(
    "rect",
    xmin = 2023.5, xmax = 2024.5,
    ymin = -Inf, ymax = Inf,
    fill = "gold",
    alpha = 0.15,
    colour = "goldenrod",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = 2024, y = 19.5,
    label = "Cicada\nyear",
    colour = "black",
    size = 5,
    fontface = "bold",
    hjust = 0.5
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  scale_x_continuous(
    breaks = sort(unique(catOccByYear$Year_num))
  ) +
  scale_y_continuous(
    name   = "Caterpillar occurrence (%)",
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.05))
  ) +
  coord_cartesian(ylim = c(0, 20)) + 
  scale_color_brewer(
    palette = "Dark2",
    name    = NULL,
    labels  = site_short
  ) +
  theme_bw(base_size = 18) +
  theme(
    # keep your existing theme settings
    axis.text.x = element_text(size = 12)
  ) + 
  labs(x = "Year") +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "right"
  ) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification.inside = c(0, 1),
    legend.direction = "vertical",
    legend.background = element_rect(
      fill = scales::alpha("white", 0.2),
      colour = NA
    ) 
  )

ggsave(
  "figures/Figure5_longterm_trends.png",
  plot = fig5,
  dpi    = 300,
  height = 5,
  width  = 7,
  units  = "in"
)


