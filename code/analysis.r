# =============================================================================
# Cicada emergence, caterpillar occurrence, and avian predation
#
# Analyses of (1) caterpillar occurrence in field surveys and (2) bird strikes
# on clay caterpillars at five North Carolina sites during 2024–2026.
#
# Required input files (relative to the working directory):
#   data/cc_cicada_analysis_data_2024-2026.csv
#   data/cicada_noise_by_site_on_day143.csv
#   data/clay_caterpillar_strikes_2024-2026.csv
#   data/long-term-CC-data-5sites.csv
#
# This script assumes the caterpillar-count file contains at least one record
# per survey ID, including surveys with no target caterpillars. If zero-record
# surveys are absent from that file, merge a survey-level sampling frame before
# calculating occurrence so that absences are represented correctly.
# =============================================================================

# 1. Setup --------------------------------------------------------------------

required_packages <- c(
  "dplyr", "emmeans", "glmmTMB", "ggplot2", "ggh4x", "lubridate",
  "patchwork", "scales", "stringr"
)
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install required packages before running: ",
       paste(missing_packages, collapse = ", "))
}
invisible(lapply(required_packages, library, character.only = TRUE))

set.seed(1) # Reproducibility for any downstream operations involving randomness.

output_dir <- "figures"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Analysis period and year coding used throughout.
analysis_years <- c("2024", "2025", "2026")
cicada_day_start <- 121L
cicada_day_end <- 160L # Exclusive; day 121 through day 159 is the cicada period.
season_day_end_exclusive <- 213L # Includes day 212 (July 31) in this data subset.

# Planned year contrasts: 2024 versus mean of 2025–2026, and 2025 versus 2026.
year_contrasts <- cbind(
  cicada_vs_noncicada = c(1, -0.5, -0.5),
  year1_vs_year2      = c(0,  0.5, -0.5)
)
stopifnot(sum(year_contrasts[, 1] * year_contrasts[, 2]) == 0)

# Site labels and visual encodings shared by figures.
site_codes <- c(
  eno = "Eno River State Park",
  jmill = "Triangle Land Conservancy - Johnston Mill Nature Preserve",
  ncbg = "NC Botanical Garden",
  unc = "UNC Chapel Hill Campus",
  pridge = "Prairie Ridge Ecostation"
)
site_short <- c(
  "Triangle Land Conservancy - Johnston Mill Nature Preserve" = "Johnston Mill",
  "UNC Chapel Hill Campus" = "UNC Chapel Hill",
  "Eno River State Park" = "Eno River",
  "NC Botanical Garden" = "NC Botanical Garden",
  "Prairie Ridge Ecostation" = "Prairie Ridge"
)
year_colors <- c("2024" = "#CC3311", "2025" = "#5B8DA8", "2026" = "#5B8DD8")
year_labels <- c(
  "2024" = "2024 (cicada year)",
  "2025" = "2025 (year +1)",
  "2026" = "2026 (year +2)"
)
year_linetypes <- c("2024" = "solid", "2025" = "solid", "2026" = "dashed")
year_linewidths <- c("2024" = 1.5, "2025" = 0.9, "2026" = 0.9)
year_point_sizes <- c("2024" = 2.3, "2025" = 1.8, "2026" = 1.8)

# Read site-level cicada density once; validate the site mapping and uniqueness.
# This file was created from analysis of audiofiles in 'code\creating_cicada_output.r'
cicada_levels <- read.csv("data/cicada_noise_by_site_on_day143.csv") |>
  mutate(Name = unname(site_codes[as.character(site)])) |>
  select(Name, cicadaIndex)
if (anyNA(cicada_levels$Name) || anyDuplicated(cicada_levels$Name) ||
    anyNA(cicada_levels$cicadaIndex)) {
  stop("Cicada-index input must contain one valid, non-missing row per focal site.")
}
if (nrow(cicada_levels) != 5L) {
  stop("Expected cicada-index values for exactly five focal sites.")
}
cicada_center <- mean(cicada_levels$cicadaIndex)

# 2. Caterpillar occurrence ---------------------------------------------------

cat_raw <- read.csv("data/cc_cicada_analysis_data_2024-2026.csv")
required_cat_cols <- c(
  "Name", "ID", "PlantFK", "LocalDate", "julianday", "Year",
  "ObservationMethod", "Group", "Quantity", "Sawfly"
)
if (!all(required_cat_cols %in% names(cat_raw))) {
  stop("Caterpillar input is missing required columns: ",
       paste(setdiff(required_cat_cols, names(cat_raw)), collapse = ", "))
}

# Collapse taxon-level records to one row per survey. Sawfly larvae recorded in
# the bee group are included with caterpillars. Do not group by taxon/group:
# doing so creates multiple pseudo-surveys and can misclassify absences.
cat_surveys <- cat_raw |>
  mutate(
    target_record =
      (Group == "caterpillar" | (Group == "bee" & dplyr::coalesce(Sawfly, FALSE))) &
      dplyr::coalesce(Quantity, 0) > 0
  ) |>
  group_by(Name, ID, PlantFK, LocalDate, julianday, Year, ObservationMethod) |>
  summarise(occurrence = as.integer(any(target_record, na.rm = TRUE)),
            .groups = "drop") |>
  filter(julianday >= cicada_day_start, julianday < season_day_end_exclusive) |>
  mutate(
    Year = factor(as.character(Year), levels = analysis_years),
    Period = factor(
      if_else(julianday >= cicada_day_start & julianday < cicada_day_end,
              "cicada", "post_cicada"),
      levels = c("cicada", "post_cicada")
    ),
    Site = factor(Name),
    Week = ceiling((julianday - 4) / 7),
    ObservationMethod = factor(ObservationMethod,
                               levels = c("Visual", "Beat sheet"))
  ) |>
  left_join(cicada_levels, by = "Name") |>
  mutate(cicadaIndex_c = cicadaIndex - cicada_center)

if (anyNA(cat_surveys$Year) || anyNA(cat_surveys$cicadaIndex)) {
  stop("Check caterpillar survey years and site names against the configured levels.")
}
if (anyDuplicated(cat_surveys[c("Name", "ID", "PlantFK", "LocalDate",
                                 "ObservationMethod")])) {
  stop("Caterpillar preparation did not produce unique survey-level rows.")
}

# Equal-site-weighted cicada index centering; week is centered over observed
# calendar weeks. The same cicada center is used in both analyses and figures.
week_center <- mean(unique(cat_surveys$Week), na.rm = TRUE)
cat_surveys <- cat_surveys |>
  mutate(Week_c = Week - week_center)
contrasts(cat_surveys$Year) <- year_contrasts

# Primary binomial mixed model. The cicada-index interaction is a site-level
# relationship based on only five sites and therefore requires cautious
# interpretation despite the larger number of survey-level observations.
cat_occurrence_model <- glmmTMB(
  occurrence ~ Year * Period + # interaction between cicada year and seasonal cicada period
    Year * cicadaIndex_c + #interaction between cicada year and site cicada index
    Week_c +               #allow for linear trend in caterpillars by week
    ObservationMethod +    #beat sheet vs visual survey
    (1 | Site),            #site-level random effect
  data = cat_surveys,
  family = binomial(link = "logit")
)
print(summary(cat_occurrence_model))
print(VarCorr(cat_occurrence_model))

# Estimated marginal probabilities by year and period, standardized at the
# mean site cicada index, mean week, and visual survey method.
cat_emm <- emmeans(
  cat_occurrence_model,
  ~ Period | Year,
  type = "response",
  at = list(cicadaIndex_c = 0, Week_c = 0,
            ObservationMethod = "Visual")
)
print(cat_emm)
print(pairs(cat_emm, reverse = TRUE))
cat_emm_df <- as.data.frame(cat_emm) |>
  rename(predicted = prob, lower_95 = asymp.LCL, upper_95 = asymp.UCL) |>
  mutate(
    Year = factor(Year, levels = analysis_years),
    Period_label = factor(Period, levels = c("cicada", "post_cicada"),
                          labels = c("Cicada\nperiod", "Post-cicada\nperiod"))
  )

# Descriptive residual autocorrelation check for one branch, one year, and one
# survey method. Interpret only where observations are regularly spaced.
cat_surveys$resid_response <- residuals(cat_occurrence_model, type = "response")
acf_data <- cat_surveys |>
  filter(Year == analysis_years[1], ObservationMethod == "Visual") |>
  arrange(Site, Week)
if (nrow(acf_data) > 0) {
  first_branch <- as.character(acf_data$PlantFK[1])
  acf_example <- acf_data |>
    filter(as.character(PlantFK) == first_branch) |>
    arrange(Week)
  if (nrow(acf_example) >= 6) {
    acf(acf_example$resid_response,
        main = "Response-residual ACF: one branch, 2024, visual surveys")
  }
} # No meaningful autocorrelation observed

# Fixed-effect predictions over the observed site-level cicada-index range.
cat_density_grid <- expand.grid(
  cicadaIndex_c = seq(min(cicada_levels$cicadaIndex) - cicada_center,
                      max(cicada_levels$cicadaIndex) - cicada_center,
                      length.out = 100),
  Year = factor(analysis_years, levels = analysis_years),
  Period = factor("cicada", levels = levels(cat_surveys$Period)),
  Week_c = 0,
  ObservationMethod = factor("Visual", levels = levels(cat_surveys$ObservationMethod))
)
contrasts(cat_density_grid$Year) <- year_contrasts
cat_density_pred <- predict(cat_occurrence_model, newdata = cat_density_grid,
                            type = "link", se.fit = TRUE, re.form = NA)
cat_density_grid <- cat_density_grid |>
  mutate(
    predicted = plogis(cat_density_pred$fit),
    lower_95 = plogis(cat_density_pred$fit - 1.96 * cat_density_pred$se.fit),
    upper_95 = plogis(cat_density_pred$fit + 1.96 * cat_density_pred$se.fit),
    cicada_density = cicadaIndex_c + cicada_center
  )

# 3. Avian predation on clay caterpillars ------------------------------------

clay_raw <- read.csv("data/clay_caterpillar_strikes_2024-2026.csv")
required_clay_cols <- c("DeployDate", "CollectionDate", "Name", "Code",
                        "Not.Found", "Bird")
if (!all(required_clay_cols %in% names(clay_raw))) {
  stop("Clay-caterpillar input is missing required columns: ",
       paste(setdiff(required_clay_cols, names(clay_raw)), collapse = ", "))
}

clay_data <- clay_raw |>
  mutate(
    DeployDate = as.Date(DeployDate, format = "%m/%d/%Y"),
    CollectionDate = as.Date(CollectionDate, format = "%m/%d/%Y"),
    Year_chr = format(DeployDate, "%Y"),
    # Use the Sunday immediately before/at the collection week as the common
    # seasonal date convention described in the original analysis.
    collect_sunday = floor_date(CollectionDate, unit = "week", week_start = 1) - days(1),
    bout_doy = yday(collect_sunday),
    Period = if_else(bout_doy >= cicada_day_start & bout_doy < cicada_day_end,
                     "cicada", "post_cicada")
  ) |>
  filter(Not.Found == 0) |>
  left_join(cicada_levels, by = "Name") |>
  mutate(
    Year = factor(Year_chr, levels = analysis_years),
    Period = factor(Period, levels = c("cicada", "post_cicada")),
    cicadaIndex_c = cicadaIndex - cicada_center,
    SamplingBout = interaction(Name, Year_chr, collect_sunday, drop = TRUE)
  )

if (anyNA(clay_data$DeployDate) || anyNA(clay_data$CollectionDate) ||
    anyNA(clay_data$Year) || anyNA(clay_data$cicadaIndex)) {
  stop("Check clay-data dates, years, and site names; one or more values are invalid.")
}
if (!all(na.omit(unique(clay_data$Bird)) %in% c(0, 1))) {
  stop("Bird response must be coded as binary 0/1 for the binomial models.")
}
clay_data <- clay_data |>
  mutate(bout_doy_c = bout_doy - mean(bout_doy, na.rm = TRUE))
contrasts(clay_data$Year) <- year_contrasts

cat("Clay observations:", nrow(clay_data), "\n",
    "Bird strikes:", sum(clay_data$Bird, na.rm = TRUE), "\n",
    "Overall strike proportion:", round(mean(clay_data$Bird, na.rm = TRUE), 3), "\n")
print(clay_data |>
        group_by(Year, Period) |>
        summarise(n_deployed = n(), n_strikes = sum(Bird, na.rm = TRUE),
                  strike_rate = mean(Bird, na.rm = TRUE), .groups = "drop"))

# Candidate models share site random intercepts to account for
# clustering and repeated measurements. The first adds sampling-bout clustering;
# the second adds a linear seasonal trend; the third omits that trend. The
# sampling-bout grouping is site × year × collection week.
avian_model_bout <- glmmTMB(
  Bird ~ Year * Period + Year * cicadaIndex_c + bout_doy_c +
    (1 | Name) + (1 | SamplingBout),
  data = clay_data, family = binomial(link = "logit")
)
avian_model_trend <- glmmTMB(
  Bird ~ Year * Period + Year * cicadaIndex_c + bout_doy_c +
    (1 | Name),
  data = clay_data, family = binomial(link = "logit")
)
avian_model_period <- glmmTMB(
  Bird ~ Year * Period + Year * cicadaIndex_c +
    (1 | Name),
  data = clay_data, family = binomial(link = "logit")
)
print(AIC(avian_model_bout, avian_model_trend, avian_model_period))
print(summary(avian_model_period))
print(VarCorr(avian_model_period))

# The final model was chosen based on AIC
avian_final_model <- avian_model_period
avian_emm <- emmeans(
  avian_final_model, ~ Period | Year, type = "response",
  at = list(cicadaIndex_c = 0)
)
print(avian_emm)
print(pairs(avian_emm, reverse = TRUE))
avian_emm_df <- as.data.frame(avian_emm) |>
  rename(predicted = prob, lower_95 = asymp.LCL, upper_95 = asymp.UCL) |>
  mutate(
    Year = factor(Year, levels = analysis_years),
    Period_label = factor(Period, levels = c("cicada", "post_cicada"),
                          labels = c("Cicada\nperiod", "Post-cicada\nperiod"))
  )

# Pulling out p-values for annotation
avian_coef <- summary(avian_final_model)$coefficients$cond
caterpillar_coef <- summary(cat_occurrence_model)$coefficients$cond
terma <- "Yearcicada_vs_noncicada:cicadaIndex_c"
termb <- "Yearcicada_vs_noncicada:Periodpost_cicada"

if (!terma %in% rownames(avian_coef)) {
  stop("Could not find coefficient: ", terma)
}

if (!termb %in% rownames(avian_coef)) {
  stop("Could not find coefficient: ", termb)
}

p_value3a <- avian_coef[terma, "Pr(>|z|)"]
p_value3b <- avian_coef[termb, "Pr(>|z|)"]

p_value4a <- caterpillar_coef[terma, "Pr(>|z|)"]
p_value4b <- caterpillar_coef[termb, "Pr(>|z|)"]


p_annotation <- function(pval) {
  p_formatted <- if (pval < 0.001) {
    # One significant digit; remove the leading zero in exponents (e.g., 4e-09 -> 4e-9)
    sub("e([+-])0+([0-9]+)$", "e\\1\\2",
        formatC(pval, format = "e", digits = 0))
  } else {
    formatC(pval, format = "f", digits = 3)
  }
  
  as.expression(list(
    bquote(italic(p) == .(p_formatted))
  ))
}

p_annotation3a <- p_annotation(p_value3a)
p_annotation3b <- p_annotation(p_value3b)
p_annotation4a <- p_annotation(p_value4a)
p_annotation4b <- p_annotation(p_value4b)

# 4. Figures ------------------------------------------------------------------

# Figure S2: observed weekly caterpillar occurrence by site. These are raw
# survey proportions averaged across methods, not model-adjusted estimates.
weekly_occ <- cat_surveys |>
  group_by(Site, Year, julianday) |>
  summarise(mean_occurrence = mean(occurrence), n_surveys = n(), .groups = "drop") |>
  filter(n_surveys > 40) |>
  mutate(Year = factor(Year, levels = c("2025", "2026", "2024")))

common_ymax <- max(weekly_occ$mean_occurrence[
  weekly_occ$Site != "UNC Chapel Hill Campus"], na.rm = TRUE)
reference_dates <- seq(as.Date("2025-01-01"), as.Date("2025-12-31"), by = "day")
tick_dates <- reference_dates[as.integer(format(reference_dates, "%d")) %in% c(1, 15)]
tick_breaks <- as.integer(format(tick_dates, "%j"))
tick_labels <- paste0(format(tick_dates, "%b-"), as.integer(format(tick_dates, "%d")))
period_levels <- c("Cicada period", "Post-cicada period")
cicada_rect <- data.frame(
  xmin = cicada_day_start, xmax = cicada_day_end, ymin = -Inf, ymax = Inf,
  period = factor("Cicada period", levels = period_levels)
)

fig_weekly <- ggplot(weekly_occ,
                     aes(julianday, mean_occurrence, color = Year, group = Year)) +
  geom_rect(data = cicada_rect,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = period),
            inherit.aes = FALSE, alpha = 0.65, color = NA) +
  geom_line(aes(linewidth = Year, linetype = Year)) +
  geom_point(aes(size = Year)) +
  scale_color_manual(values = year_colors, labels = year_labels,
                     breaks = analysis_years, name = NULL) +
  scale_linewidth_manual(values = year_linewidths, guide = "none") +
  scale_linetype_manual(values = year_linetypes, guide = "none") +
  scale_size_manual(values = year_point_sizes, guide = "none") +
  facet_wrap(~ Site, ncol = 2, scales = "free_y",
             labeller = labeller(Site = site_short)) +
  ggh4x::facetted_pos_scales(y = list(
    Site != "UNC Chapel Hill Campus" ~ scale_y_continuous(
      labels = label_percent(accuracy = 1), limits = c(0, common_ymax),
      expand = expansion(mult = c(0, 0.06))),
    Site == "UNC Chapel Hill Campus" ~ scale_y_continuous(
      labels = label_percent(accuracy = 1), limits = c(0, 0.06),
      breaks = seq(0, 0.06, 0.01), expand = expansion(mult = c(0, 0)))
  )) +
  scale_x_continuous(breaks = tick_breaks, labels = tick_labels) +
  scale_fill_manual(values = c("Cicada period" = "grey85",
                               "Post-cicada period" = "white"),
                    limits = period_levels, breaks = period_levels,
                    drop = FALSE, name = NULL) +
  labs(x = "Date", y = "Observed caterpillar occurrence") +
  guides(
    color = guide_legend(override.aes = list(
      linewidth = c(1.5, 0.9, 0.9), linetype = c("solid", "solid", "dashed"),
      size = c(2.3, 1.8, 1.8))),
    fill = guide_legend(order = 2)
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.3, color = "grey88"),
    legend.position = "inside", legend.position.inside = c(0.75, 0.12),
    legend.background = element_rect(fill = "white", color = "grey70"),
    legend.key.width = unit(1.8, "cm"),
    strip.background = element_rect(fill = "grey95", color = "grey70"),
    strip.text = element_text(size = 9, face = "bold")
  )
print(fig_weekly)
ggsave(file.path(output_dir, "FigureS2_weekly_caterpillar_occurrence_by_site.png"),
       fig_weekly, dpi = 300, width = 7.5, height = 9, units = "in")

# Figure 3: clay-caterpillar bird strikes by site cicada index and season.
site_cicada_clay <- clay_data |>
  distinct(Name, cicadaIndex, cicadaIndex_c) |>
  arrange(cicadaIndex)
bird_density_grid <- expand.grid(
  cicadaIndex_c = seq(min(site_cicada_clay$cicadaIndex_c),
                      max(site_cicada_clay$cicadaIndex_c), length.out = 100),
  Year = factor(analysis_years, levels = analysis_years),
  Period = factor("cicada", levels = levels(clay_data$Period))
)
contrasts(bird_density_grid$Year) <- year_contrasts
bird_density_pred <- predict(avian_final_model, newdata = bird_density_grid,
                             type = "link", se.fit = TRUE, re.form = NA)
bird_density_grid <- bird_density_grid |>
  mutate(
    predicted = plogis(bird_density_pred$fit),
    lower_95 = plogis(bird_density_pred$fit - 1.96 * bird_density_pred$se.fit),
    upper_95 = plogis(bird_density_pred$fit + 1.96 * bird_density_pred$se.fit),
    cicada_density = cicadaIndex_c + cicada_center
  )
site_bird_period_means <- clay_data |>
  group_by(Name, Year, Period) |>
  summarise(mean_strike = mean(Bird), .groups = "drop") |>
  mutate(
    Year = factor(Year, levels = analysis_years),
    Period_label = factor(Period, levels = c("cicada", "post_cicada"),
                          labels = c("Cicada\nperiod", "Post-cicada\nperiod"))
  )
site_bird_cicada_means <- clay_data |>
  filter(Period == "cicada") |>
  group_by(Name, Year) |>
  summarise(mean_strike = mean(Bird), cicadaIndex = first(cicadaIndex),
            .groups = "drop") |>
  mutate(Year = factor(Year, levels = analysis_years))

base_fig_theme <- theme_bw(base_size = 28) + theme(panel.grid.minor = element_blank())

p3a <- ggplot(bird_density_grid,
              aes(cicada_density, predicted, color = Year, fill = Year)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), alpha = 0.15,
              color = NA, show.legend = FALSE) +
  geom_line(linewidth = 2) +
  geom_point(data = site_bird_cicada_means,
             aes(x = cicadaIndex, y = mean_strike, color = Year), size = 4) +
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_fill_manual(values = year_colors, guide = "none") +
  scale_y_continuous(labels = label_percent(accuracy = 1), limits = c(0, NA)) +
  labs(x = "Site cicada index", y = "Bird-strike probability", color = NULL) +
  base_fig_theme +
  theme(
    axis.title.x = element_text(
      margin = margin(t = -20, unit = "pt")
    )
  ) + 
  annotate(
    "text",
    x = 0.075, y = 0.37,
    label = p_annotation3a,
    colour = "black",
    size = 10,
    hjust = 0.5
  )

p3b <- ggplot(avian_emm_df,
              aes(Period_label, predicted, color = Year, group = Year)) +
  geom_errorbar(aes(ymin = lower_95, ymax = upper_95), width = 0.08,
                position = position_dodge(width = 0.25), show.legend = FALSE) +
  geom_line(position = position_dodge(width = 0.25), linewidth = 2) +
  geom_point(position = position_dodge(width = 0.25), size = 4) +
  geom_point(data = site_bird_period_means,
             aes(x = Period_label, y = mean_strike, color = Year),
             position = position_dodge(width = 0.25), shape = 1, size = 4,
             alpha = 0.5, show.legend = FALSE) +
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_y_continuous(labels = label_percent(accuracy = 1), limits = c(0, NA)) +
  labs(x = NULL, y = "Bird-strike probability", color = NULL) + 
  base_fig_theme +
  # Match Figure 4's Period tick-label styling
  theme(axis.text.x = element_text(size = 28, colour = "black")) + 
  annotate(
    "text",
    x = 1.5, y = 0.37,
    label = p_annotation3b,
    colour = "black",
    size = 10,
    hjust = 0.5
    )


fig3 <- (p3a + p3b) +
  plot_layout(ncol = 2, widths = c(1.1, 0.9), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom",
        legend.text = element_text(size = 24))

ggsave(file.path(output_dir, "Figure3_clay_cat_strikes.png"), fig3,
       dpi = 300, height = 7, width = 14, units = "in")

# Figure 4: caterpillar occurrence predictions and observed site summaries.
site_year_means <- cat_surveys |>
  group_by(Site, Year) |>
  summarise(mean_occurrence = mean(occurrence),
            cicadaIndex_c = first(cicadaIndex_c), .groups = "drop") |>
  mutate(cicada_density = cicadaIndex_c + cicada_center)
site_year_period_means <- cat_surveys |>
  group_by(Site, Year, Period) |>
  summarise(mean_occurrence = mean(occurrence), .groups = "drop") |>
  mutate(
    Year = factor(Year, levels = analysis_years),
    Period_label = factor(Period, levels = c("cicada", "post_cicada"),
                          labels = c("Cicada\nperiod", "Post-cicada\nperiod"))
  )

p4a <- ggplot(cat_density_grid,
              aes(cicada_density, predicted, color = Year, fill = Year)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), alpha = 0.15,
              color = NA, show.legend = FALSE) +
  geom_line(linewidth = 2) +
  # Redraw 2024 last so it appears on top
  geom_line(
    data = dplyr::filter(cat_density_grid, as.character(Year) == "2024"),
    linewidth = 2,
    show.legend = FALSE
  ) +
  geom_point(data = site_year_means,
             aes(x = cicada_density, y = mean_occurrence, color = Year), size = 4) +
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_fill_manual(values = year_colors, guide = "none") +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  coord_cartesian(ylim = c(0, 0.25)) +
  labs(x = "Site cicada index", y = "Caterpillar occurrence", color = NULL) +
  base_fig_theme +
  theme(
    axis.title.x = element_text(
      margin = margin(t = -20, unit = "pt")
    )
  ) + 
  annotate(
    "text",
    x = 0.075, y = 0.24,
    label = p_annotation4a,
    colour = "black",
    size = 10,
    hjust = 0.5
  )

p4b <- ggplot(cat_emm_df,
              aes(Period_label, predicted, color = Year, group = Year)) +
  geom_errorbar(aes(ymin = lower_95, ymax = upper_95), width = 0.08,
                position = position_dodge(width = 0.2), show.legend = FALSE) +
  geom_line(position = position_dodge(width = 0.2), linewidth = 2) +
  geom_point(position = position_dodge(width = 0.2), size = 4) +
  geom_point(data = site_year_period_means,
             aes(x = Period_label, y = mean_occurrence, color = Year),
             position = position_dodge(width = 0.2), shape = 1, size = 4,
             alpha = 0.5, show.legend = FALSE) +
  scale_color_manual(values = year_colors, labels = year_labels) +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  coord_cartesian(ylim = c(0, 0.25)) +
  labs(x = NULL, y = "Caterpillar occurrence", color = NULL) + 
  base_fig_theme + 
  # Match Figure 4's Period tick-label styling
  theme(axis.text.x = element_text(size = 28, colour = "black")) + 
  annotate(
    "text",
    x = 1.5, y = 0.24,
    label = p_annotation4b,
    colour = "black",
    size = 10,
    hjust = 0.5
  )

fig4 <- (p4a + p4b) +
  plot_layout(ncol = 2, widths = c(1.1, 0.9), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom",
        legend.text = element_text(size = 24))

ggsave(file.path(output_dir, "Figure4_caterpillar_occurrence.png"), fig4,
       dpi = 300, height = 7, width = 14, units = "in")

# Figure 5: long-term survey-level caterpillar occurrence at the focal sites.
long_term_raw <- read.csv("data/long-term-CC-data-5sites.csv")
required_long_cols <- c("Name", "ID", "Year", "Group")
if (!all(required_long_cols %in% names(long_term_raw))) {
  stop("Long-term input is missing required columns: ",
       paste(setdiff(required_long_cols, names(long_term_raw)), collapse = ", "))
}
long_term_occ <- long_term_raw |>
  mutate(is_caterpillar = Group == "caterpillar") |>
  group_by(Name, ID, Year) |>
  summarise(occurrence = any(is_caterpillar, na.rm = TRUE), .groups = "drop") |>
  mutate(Year = as.integer(as.character(Year)))
long_term_by_year <- long_term_occ |>
  group_by(Name, Year) |>
  summarise(n_surveys = n(), percent_occurrence = 100 * mean(occurrence),
            .groups = "drop")

fig5 <- ggplot(long_term_by_year,
               aes(Year, percent_occurrence, color = Name, group = Name)) +
  annotate("rect", xmin = 2023.5, xmax = 2024.5, ymin = -Inf, ymax = Inf,
           fill = "gold", alpha = 0.15, color = "goldenrod", linewidth = 0.6) +
  annotate(
    "text",
    x = 2024, y = 22,
    label = "Cicada\nyear",
    colour = "black",
    size = 5,
    fontface = "bold",
    hjust = 0.5
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = sort(unique(long_term_by_year$Year))) +
  scale_y_continuous(name = "Caterpillar occurrence (%)",
                     labels = function(x) paste0(x, "%")) +
  scale_color_brewer(palette = "Dark2", name = NULL, labels = site_short) +
  coord_cartesian(ylim = c(0, 23)) +
  labs(x = "Year") +
  theme_bw(base_size = 20) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.99),
    legend.justification.inside = c(0, 1),
    legend.direction = "vertical",
    legend.background = element_rect(
      fill = scales::alpha("white", 0.2),
      colour = NA
    ),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(file.path(output_dir, "Figure5_longterm_trends.png"), fig5,
       dpi = 300, height = 5, width = 7, units = "in")

# 5. Session and reproducibility information ---------------------------------
print(sessionInfo())

#R version 4.6.1 (2026-06-24 ucrt)
#Platform: x86_64-w64-mingw32/x64
#Running under: Windows 10 x64 (build 19045)

#Matrix products: default
#LAPACK version 3.12.1

#locale:
#  [1] LC_COLLATE=English_United States.utf8  LC_CTYPE=English_United States.utf8    LC_MONETARY=English_United States.utf8
#[4] LC_NUMERIC=C                           LC_TIME=English_United States.utf8    

#time zone: America/New_York
#tzcode source: internal

#attached base packages:
#  [1] stats     graphics  grDevices utils     datasets  methods   base     

#other attached packages:
#  [1] ggh4x_0.3.1        gsheet_0.4.6       scales_1.4.0       patchwork_1.3.2    ggplot2_4.0.3      emmeans_2.0.4     
#[7] glmmTMB_1.1.14     maps_3.4.3         curl_8.0.0         terra_1.9-50       sf_1.1-3           tigris_2.3.0      
3[13] lubridate_1.9.5    dplyr_1.2.1        stringr_1.6.0      warbleR_1.1.38     NatureSounds_1.0.5 knitr_1.51        
#[19] seewave_2.2.4      tuneR_1.4.7       

#loaded via a namespace (and not attached):
#  [1] tidyselect_1.2.1    farver_2.1.2        S7_0.2.2            timechange_0.4.0    estimability_2.0.0  lifecycle_1.0.5    
#[7] magrittr_2.0.5      compiler_4.6.1      rlang_1.3.0         tools_4.6.1         utf8_1.2.6          labeling_0.4.3     
#[13] bit_4.6.0           classInt_0.4-11     RColorBrewer_1.1-3  KernSmooth_2.23-26  withr_3.0.3         purrr_1.2.2        
#[19] numDeriv_2016.8-1.1 stats4_4.6.1        grid_4.6.1          e1071_1.7-17        MASS_7.3-65         signal_1.8-1       
#[25] cli_3.6.6           mvtnorm_1.4-2       crayon_1.5.3        ragg_1.5.2          reformulas_0.4.4    generics_0.1.4     
#[31] otel_0.2.0          rstudioapi_0.19.0   httr_1.4.8          tzdb_0.5.0          minqa_1.2.8         DBI_1.3.0          
#[37] pbapply_1.7-5       proxy_0.4-29        fftw_1.0-9          splines_4.6.1       parallel_4.6.1      vctrs_0.7.3        
#[43] boot_1.3-32         Matrix_1.7-5        sandwich_3.1-3      hms_1.1.4           bit64_4.8.4         systemfonts_1.3.2  
#[49] tidyr_1.3.2         units_1.0-1         glue_1.8.1          nloptr_2.2.1        dtw_1.23-3          codetools_0.2-20   
#[55] cowplot_1.2.0       stringi_1.8.9       gtable_0.3.6        lme4_2.0-6          tibble_3.3.1        pillar_1.11.1      
#[61] rappdirs_0.3.4      R6_2.6.1            TMB_1.9.25          textshaping_1.0.5   Rdpack_2.6.6        vroom_1.7.1        
#[67] evaluate_1.0.5      lattice_0.22-9      readr_2.2.0         rbibutils_2.4.1     class_7.3-23        Rcpp_1.1.2         
#[73] coda_0.19-4.1       nlme_3.1-169        mgcv_1.9-4          xfun_0.60           zoo_1.9-0           pkgconfig_2.0.3    
