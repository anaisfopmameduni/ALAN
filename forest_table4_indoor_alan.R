# ============================================================
# Forest plot for Table 4: indoor ALAN, Model 3 stratified
# Reads the numeric results written by table4_stratified_indoor_alan.R
# (run that script first).
# Output: output/forest_table4_indoor.png / .pdf
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

results <- read.csv("output/table4_indoor_numeric_results.csv",
                    stringsAsFactors = FALSE)

# ---------------- settings ----------------
exposure_labels <- c("Total darkness", "Almost dark", "Tenuous", "Bright")
outcome_levels  <- c("Obesity", "Diabetes")
strat_levels    <- c("Sex", "Chronotype", "City")
sub_levels      <- c("Male", "Female",
                     "Morning", "Intermediate", "Evening",
                     "Barcelona", "Madrid")

forest_xlim   <- c(0.4, 8)
forest_breaks <- c(0.5, 1, 2, 4, 8)
forest_colours <- c("#08519C", "#4292C6", "#9ECAE1")

stopifnot(all(results$category %in% exposure_labels),
          all(results$outcome %in% outcome_levels),
          all(results$stratification %in% strat_levels),
          all(results$subgroup %in% sub_levels))

# ---------------- plot data ----------------
# One shared y label per subgroup: N for obesity | N for diabetes
n_lab <- results %>%
  distinct(outcome, stratification, subgroup, model_N) %>%
  pivot_wider(names_from = outcome, values_from = model_N) %>%
  mutate(
    stratification = factor(stratification, levels = strat_levels),
    subgroup = factor(subgroup, levels = sub_levels),
    ylab = paste0(subgroup, " (N= ", Obesity, " | ", Diabetes, ")")
  ) %>%
  arrange(stratification, subgroup)

d <- results %>%
  filter(category != exposure_labels[1]) %>%
  mutate(
    stratification = factor(stratification, levels = strat_levels),
    subgroup = factor(subgroup, levels = sub_levels),
    outcome = factor(outcome, levels = outcome_levels),
    category = factor(category, levels = exposure_labels[-1])
  ) %>%
  left_join(select(n_lab, stratification, subgroup, ylab),
            by = c("stratification", "subgroup")) %>%
  filter(is.finite(OR), is.finite(LCI), is.finite(UCI)) %>%
  mutate(
    ylab = factor(ylab, levels = rev(n_lab$ylab)),
    lo = pmax(LCI, forest_xlim[1]),
    hi = pmin(UCI, forest_xlim[2])
  )

# ---------------- plot ----------------
forest_combined <- ggplot(d, aes(x = OR, y = ylab, colour = category)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi), orientation = "y",
                 position = position_dodge(width = 0.6)) +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  scale_x_log10(breaks = forest_breaks,
                labels = function(x) format(x, scientific = FALSE, trim = TRUE,
                                            drop0trailing = TRUE)) +
  scale_colour_manual(values = forest_colours) +
  coord_cartesian(xlim = forest_xlim) +
  facet_grid(stratification ~ outcome, scales = "free_y", space = "free_y",
             switch = "y") +
  labs(title = "Table 4: Indoor ALAN",
       x = "Odds ratio (95% CI, log scale)", y = NULL,
       colour = "Indoor ALAN (ref = total darkness)") +
  theme_bw(base_size = 11) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "bold"),
        strip.text.x = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey92"),
        legend.position = "bottom",
        panel.grid.minor = element_blank())

dir.create("output", recursive = TRUE, showWarnings = FALSE)
ggsave("output/forest_table4_indoor.png", forest_combined,
       width = 11, height = 6.5, dpi = 300)
ggsave("output/forest_table4_indoor.pdf", forest_combined,
       width = 11, height = 6.5)

forest_combined