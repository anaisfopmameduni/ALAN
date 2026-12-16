# ============================================================
# Forest plot for Tables 4 and 5 (Model 3, stratified):
# indoor ALAN and outdoor ALAN (MSI-GR), obesity and diabetes,
# in one figure with shared y labels (strata and subgroups).
#
# Reads the numeric results written by
#   table4_stratified_indoor_alan.R
#   table5_stratified_outdoor_alan.R
# (run those scripts first).
#
# Output: output/forest_table4_5_stratified.png / .pdf
#         output/forest_table4_5_sample_sizes.csv
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggh4x)

indoor  <- read.csv("output/table4_indoor_numeric_results.csv",
                    stringsAsFactors = FALSE)
outdoor <- read.csv("output/table5_outdoor_numeric_results.csv",
                    stringsAsFactors = FALSE)

# ---------------- settings ----------------
group_levels <- c("Indoor ALAN", "Outdoor ALAN (MSI-GR)")

indoor_labels  <- c("Total darkness", "Almost dark", "Tenuous", "Bright")
outdoor_labels <- c("Lowest tertile", "Middle tertile", "Highest tertile")

outcome_levels <- c("Obesity", "Diabetes")
strat_levels   <- c("Sex", "Chronotype", "City")
sub_levels     <- c("Male", "Female",
                    "Morning", "Intermediate", "Evening",
                    "Barcelona", "Madrid")

# x-axis range per exposure group
xlim_by_group <- list(
  "Indoor ALAN"           = c(0.4, 8),
  "Outdoor ALAN (MSI-GR)" = c(0.125, 16)
)
forest_breaks <- c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16)

# greyscale: black -> grey -> light grey (lowest to highest non-reference level)
forest_colours <- c(
  "Almost dark"     = "#000000",
  "Tenuous"         = "#7F7F7F",
  "Bright"          = "#BFBFBF",
  "Middle tertile"  = "#000000",
  "Highest tertile" = "#9A9A9A"
)

stopifnot(
  all(indoor$category  %in% indoor_labels),
  all(outdoor$category %in% outdoor_labels),
  all(c(indoor$outcome, outdoor$outcome) %in% outcome_levels),
  all(c(indoor$stratification, outdoor$stratification) %in% strat_levels),
  all(c(indoor$subgroup, outdoor$subgroup) %in% sub_levels)
)

# ---------------- combine ----------------
results <- bind_rows(
  indoor  %>% mutate(exposure_group = group_levels[1],
                     ref = indoor_labels[1]),
  outdoor %>% mutate(exposure_group = group_levels[2],
                     ref = outdoor_labels[1])
)

# sample sizes for reference (not shown in the figure)
results %>%
  distinct(exposure_group, outcome, stratification, subgroup, model_N) %>%
  arrange(exposure_group, outcome, stratification, subgroup) %>%
  write.csv("output/forest_table4_5_sample_sizes.csv", row.names = FALSE)

# ---------------- plot data ----------------
d <- results %>%
  filter(category != ref) %>%
  mutate(
    exposure_group = factor(exposure_group, levels = group_levels),
    stratification = factor(stratification, levels = strat_levels),
    subgroup       = factor(subgroup, levels = rev(sub_levels)),
    outcome        = factor(outcome, levels = outcome_levels),
    category       = factor(category, levels = names(forest_colours)),
    x_lo = vapply(as.character(exposure_group), function(g) xlim_by_group[[g]][1], numeric(1)),
    x_hi = vapply(as.character(exposure_group), function(g) xlim_by_group[[g]][2], numeric(1))
  ) %>%
  filter(is.finite(OR), is.finite(LCI), is.finite(UCI)) %>%
  mutate(lo = pmax(LCI, x_lo), hi = pmin(UCI, x_hi))

# invisible points that fix each group's x-axis range
axis_limits <- bind_rows(lapply(group_levels, function(g) {
  tidyr::crossing(
    exposure_group = factor(g, levels = group_levels),
    outcome        = factor(outcome_levels, levels = outcome_levels),
    stratification = factor(strat_levels, levels = strat_levels),
    OR             = xlim_by_group[[g]]
  )
}))

# ---------------- plot ----------------
forest_all <- ggplot(d, aes(x = OR, y = subgroup, colour = category)) +
  geom_blank(data = axis_limits, aes(x = OR), inherit.aes = FALSE) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi), orientation = "y",
                 position = position_dodge(width = 0.6)) +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  scale_x_log10(breaks = forest_breaks,
                labels = function(x) format(x, scientific = FALSE, trim = TRUE,
                                            drop0trailing = TRUE)) +
  scale_colour_manual(values = forest_colours, breaks = names(forest_colours)) +
  facet_nested(stratification ~ exposure_group + outcome,
               scales = "free", space = "free_y", switch = "y",
               nest_line = element_line(colour = "grey30")) +
  labs(x = "Odds ratio (95% CI, log scale)", y = NULL, colour = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  theme_bw(base_size = 11) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "bold"),
        strip.text.x = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey92"),
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        panel.spacing.x = unit(0.5, "lines"),
        axis.text.x = element_text(size = 8))

dir.create("output", recursive = TRUE, showWarnings = FALSE)
ggsave("output/forest_table4_5_stratified.png", forest_all,
       width = 14, height = 6.5, dpi = 300)
ggsave("output/forest_table4_5_stratified.pdf", forest_all,
       width = 14, height = 6.5)

forest_all