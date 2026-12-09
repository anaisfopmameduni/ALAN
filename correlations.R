# ---- Packages ----
pkgs <- c("haven", "dplyr", "ggplot2", "tidyr")
new  <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))

dir.create("output", showWarnings = FALSE)

# ---- 1. Load data (EDIT THE PATH) ----
# Use the same file your data_preparation.R reads as `main`
# (the Barcelona + Madrid file, which has the outdoor light variables)
path <- "data/MCC ALAN BCN MDR Work.dta"
dat  <- haven::read_dta(path, encoding = "windows-1252")
dat  <- haven::zap_labels(dat)

# ---- 2. Select the light variables by name pattern ----
# Matches e.g. msibglongest, msibg_longest, impmsigrcurrent, melbglongest, vlggrcurrent
pattern <- "^(imp)?(msi|mel|vlg)(bg|gr)_?(longest|current)$"
light_vars <- grep(pattern, names(dat), ignore.case = TRUE, value = TRUE)

# Continuous variables only; check what was found
print(light_vars)

# Optional: drop current-residence variables if you only want longest
# light_vars <- grep("longest", light_vars, value = TRUE)

# ---- 3. Keep numeric columns and rename for readable labels ----
x <- dat[, light_vars, drop = FALSE] |>
  dplyr::mutate(across(everything(), as.numeric))

# Report missingness and basic ranges
print(sapply(x, function(v) c(n = sum(!is.na(v)), min = min(v, na.rm = TRUE),
                              median = median(v, na.rm = TRUE),
                              max = max(v, na.rm = TRUE))))

# ---- 4. Spearman correlation matrix with p-values ----
vars <- names(x)
k <- length(vars)
rho <- matrix(NA_real_, k, k, dimnames = list(vars, vars))
pv  <- matrix(NA_real_, k, k, dimnames = list(vars, vars))
nn  <- matrix(NA_integer_, k, k, dimnames = list(vars, vars))

for (i in seq_len(k)) {
  for (j in seq_len(k)) {
    ok <- complete.cases(x[[i]], x[[j]])
    nn[i, j] <- sum(ok)
    if (i == j) { rho[i, j] <- 1; pv[i, j] <- NA; next }
    if (sum(ok) > 2) {
      ct <- suppressWarnings(cor.test(x[[i]][ok], x[[j]][ok], method = "spearman", exact = FALSE))
      rho[i, j] <- unname(ct$estimate)
      pv[i, j]  <- ct$p.value
    }
  }
}

round(rho, 3)

# ---- 5. Save tables ----
write.csv(round(rho, 4), "output/light_spearman_rho.csv")
write.csv(signif(pv, 3), "output/light_spearman_pvalues.csv")
write.csv(nn, "output/light_pairwise_n.csv")

# ---- 6. Heatmap ----
plot_df <- as.data.frame(as.table(rho)) |>
  setNames(c("Var1", "Var2", "rho"))
plot_df$Var1 <- factor(plot_df$Var1, levels = vars)
plot_df$Var2 <- factor(plot_df$Var2, levels = rev(vars))

p <- ggplot(plot_df, aes(Var1, Var2, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.8) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, limits = c(-1, 1), name = "Spearman\nrho") +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "Spearman correlations: outdoor light variables") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("output/light_correlation_heatmap.png", p, width = 9, height = 8, dpi = 300)
p


# matrix with only longest residence vars
library(dplyr)
library(ggplot2)
library(reshape2)

indoor_dat <- readRDS("data/cleaned_analysis_data_indoor.rds")

longest_vars <- c(
  "ms_bg_longest",
  "ms_gr_longest",
  "impaired_ms_gr_longest",
  "melanopic_pigment_gr_longest",
  "impaired_melanopic_pigment_gr_longest"
)

cor_data <- indoor_dat %>%
  select(all_of(longest_vars)) %>%
  mutate(across(everything(), as.numeric))

cor_matrix <- cor(cor_data, use = "complete.obs", method = 'spearman')
round(cor_matrix, 3)

# Heatmap
melted_cor <- melt(cor_matrix, na.rm = TRUE)

ggplot(melted_cor, aes(Var2, Var1, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", value)), size = 3) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0, limits = c(-1, 1),
    name = "Spearman rho"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = NULL, y = NULL,
    title = "Correlations of outdoor ALAN measures at longest residence"
  )

ggsave(
  "output/correlation_matrix_longest_residence.png",
  width = 7, height = 6, dpi = 300
)

# Save numeric matrix
write.csv(
  round(cor_matrix, 3),
  "output/correlation_matrix_longest_residence.csv",
  row.names = TRUE
)







