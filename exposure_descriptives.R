library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)
library(ggplot2)

outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

outdoor_exposures <- c(
  ms_gr_longest          = "MSI-GR",
  impaired_ms_gr_longest = "MSI impact-GR",
  vlggr_longest          = "Visual light-GR",
  impvlggr_longest       = "Visual light impact-GR"
)
stopifnot(all(names(outdoor_exposures) %in% names(outdoor_dat)))

expo <- outdoor_dat %>%
  select(all_of(names(outdoor_exposures))) %>%
  mutate(across(everything(), ~ as.numeric(haven::zap_labels(.x))))

# ---------------- Supplementary descriptives ----------------
fmt <- function(x, d = 3) formatC(x, digits = d, format = "g")

desc <- bind_rows(lapply(names(outdoor_exposures), function(v) {
  x <- expo[[v]]
  q <- quantile(x, c(0.25, 0.5, 0.75, 1/3, 2/3), na.rm = TRUE)
  data.frame(
    Exposure = outdoor_exposures[[v]],
    N = sum(!is.na(x)),
    `Missing, n` = sum(is.na(x)),
    `Mean (SD)` = sprintf("%s (%s)", fmt(mean(x, na.rm = TRUE)), fmt(sd(x, na.rm = TRUE))),
    `Median (IQR)` = sprintf("%s (%s, %s)", fmt(q[2]), fmt(q[1]), fmt(q[3])),
    Range = sprintf("%s to %s", fmt(min(x, na.rm = TRUE)), fmt(max(x, na.rm = TRUE))),
    `Tertile cut-points` = sprintf("%s, %s", fmt(q[4]), fmt(q[5])),
    check.names = FALSE
  )
}))

write.csv(desc, "output/supp_outdoor_exposure_descriptives.csv", row.names = FALSE)

# ---------------- Spearman correlations ----------------
cor_mat <- cor(expo, use = "pairwise.complete.obs", method = "spearman")
dimnames(cor_mat) <- list(unname(outdoor_exposures), unname(outdoor_exposures))
write.csv(cor_mat, "output/supp_outdoor_exposure_correlations.csv")

cor_chr <- matrix(sprintf("%.2f", cor_mat), nrow = nrow(cor_mat),
                  dimnames = dimnames(cor_mat))
cor_chr[upper.tri(cor_chr)] <- ""

cor_tbl <- data.frame(Exposure = rownames(cor_chr), cor_chr,
                      check.names = FALSE, row.names = NULL)
# ---------------- Word output (same style as the main tables) ----------------
thin <- fp_border(color = "black", width = 0.75)
style_ft <- function(ft, left_cols = 1) {
  ft %>%
    border_remove() %>%
    font(fontname = "Arial", part = "all") %>%
    fontsize(size = 7.5, part = "all") %>%
    bg(bg = "#D9D9D9", part = "header") %>%
    bold(part = "header") %>%
    align(align = "center", part = "all") %>%
    align(j = left_cols, align = "left", part = "all") %>%
    hline_top(border = thin, part = "header") %>%
    hline_bottom(border = thin, part = "header") %>%
    hline_bottom(border = thin, part = "body") %>%
    padding(padding = 3, part = "all") %>%
    font(fontname = "Arial", part = "footer") %>%
    fontsize(size = 7, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
}

ft_desc <- flextable(desc) %>%
  add_footer_lines(c(
    "Exposures at the longest residence; descriptives use all participants in the outdoor dataset.",
    "SD = standard deviation; IQR = interquartile range."
  )) %>% style_ft()

ft_cor <- flextable(cor_tbl) %>%
  add_footer_lines("Spearman correlation coefficients (pairwise complete observations).") %>%
  style_ft()

doc <- read_docx() %>%
  body_add_par("Supplementary Table. Descriptives of outdoor ALAN exposures at the longest residence",
               style = "Normal") %>%
  body_add_flextable(ft_desc) %>%
  body_add_break() %>%
  body_add_par("Supplementary Table. Correlations between outdoor ALAN exposures",
               style = "Normal") %>%
  body_add_flextable(ft_cor)

print(doc, target = "output/Supp_outdoor_exposures_descriptives_correlations.docx")

# ---------------- Optional heatmap ----------------
heat <- as.data.frame(as.table(cor_mat)) %>%
  setNames(c("x", "y", "rho"))

p <- ggplot(heat, aes(x, y, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
  scale_fill_gradient(low = "grey95", high = "grey30", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, fill = "Spearman\nrho") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("output/supp_outdoor_exposure_correlations.png", p,
       width = 5.5, height = 4.5, dpi = 300)

ft_desc
ft_cor