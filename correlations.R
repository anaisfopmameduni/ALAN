# ============================================================
# correlations.R
# Spearman correlations of outdoor light variables (greyscale)
#  Fig 1: 4x4 main-text matrix (longest residence)
#  Fig 2: longest vs current correlation table
#  Fig 3: full matrix (melanopic duplicates dropped), supplement
# ============================================================

library(dplyr)
library(haven)
library(ggplot2)
library(flextable)
library(officer)

dir.create("output", showWarnings = FALSE)

# ---- 1. Data: same restrictions as outdoor analysis dataset ----
master <- readRDS("data/master_analysis.rds")

dat <- master %>%
  filter(
    as.numeric(haven::zap_labels(tipocancer)) == 0,
    is.na(nightever) | as.numeric(haven::zap_labels(nightever)) != 1,
    area %in% c("BCN", "Madrid")
  )
dat <- haven::zap_labels(dat)
stopifnot(nrow(dat) == 1475)

# ---- 2. Light variables ----
pattern <- "^(imp)?(msi|mel|vlg)(bg|gr)_?(longest|current)$"
light_vars <- grep(pattern, names(dat), ignore.case = TRUE, value = TRUE)

core_names <- c(msigr = "MSI-GR", msibg = "MSI-BG",
                melgr = "Melanopic-GR", melbg = "Melanopic-BG",
                vlggr = "Visual light-GR")

key_of <- function(v) tolower(gsub("_", "", v))

make_label <- function(v) {
  key  <- key_of(v)
  imp  <- grepl("^imp", key)
  res  <- ifelse(grepl("longest$", key), "longest", "current")
  core <- sub("(longest|current)$", "", sub("^imp", "", key))
  paste0(core_names[core], ifelse(imp, " intensity", ""), " (", res, ")")
}

# order: longest then current; within each, base then intensity version
cores  <- c("msigr", "msibg", "vlggr", "melgr", "melbg")
target <- unlist(lapply(c("longest", "current"), function(r)
  unlist(lapply(cores, function(c) c(paste0(c, r), paste0("imp", c, r))))))
light_vars <- light_vars[order(match(key_of(light_vars), target))]
print(light_vars)

x <- dat[, light_vars, drop = FALSE] %>%
  mutate(across(everything(), as.numeric))

print(sapply(x, function(v) c(n = sum(!is.na(v)), min = min(v, na.rm = TRUE),
                              median = median(v, na.rm = TRUE),
                              max = max(v, na.rm = TRUE))))

# ---- 3. Full Spearman matrix (pairwise complete) ----
vars <- names(x)
k    <- length(vars)

rho <- cor(x, use = "pairwise.complete.obs", method = "spearman")
nn  <- crossprod(!is.na(as.matrix(x)))
pv  <- outer(seq_len(k), seq_len(k), Vectorize(function(i, j) {
  if (i == j) return(NA_real_)
  suppressWarnings(
    cor.test(x[[i]], x[[j]], method = "spearman", exact = FALSE)$p.value)
}))
dimnames(pv) <- dimnames(rho)


lab <- setNames(make_label(vars), vars)

# ---- 4. Plot helper (greyscale) ----
plot_heatmap <- function(r, labels, title, file, width, height,
                         txt = 3, split_at = NULL, base = 11) {
  kk <- nrow(r)
  df <- as.data.frame(as.table(r))
  names(df) <- c("Var1", "Var2", "rho")
  df$Var1 <- factor(labels[as.character(df$Var1)], levels = labels[rownames(r)])
  df$Var2 <- factor(labels[as.character(df$Var2)],
                    levels = rev(labels[rownames(r)]))
  
  p <- ggplot(df, aes(Var1, Var2, fill = rho)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", rho), colour = rho > 0.5),
              size = txt, show.legend = FALSE) +
    scale_fill_gradient(low = "white", high = "grey10",
                        limits = c(-1, 1), name = "Spearman\nrho") +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black")) +
    coord_fixed() +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = base) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())
  
  if (!is.null(split_at)) {
    p <- p +
      geom_vline(xintercept = split_at + 0.5, linewidth = 0.8) +
      geom_hline(yintercept = kk - split_at + 0.5, linewidth = 0.8)
  }
  ggsave(file, p, width = width, height = height, dpi = 300)
  p
}

# ---- 5. Figure 1: four main exposures, longest residence ----
pick <- function(k_) {
  v <- light_vars[key_of(light_vars) == k_]
  stopifnot(length(v) == 1)
  v
}
vars4 <- c(pick("msigrlongest"), pick("vlggrlongest"),
           pick("impmsigrlongest"), pick("impvlggrlongest"))

lab4 <- sub(" \\(longest\\)", "", lab[vars4])
rho4 <- rho[vars4, vars4]

print(round(rho4, 3))

fig1 <- plot_heatmap(
  rho4, lab4,
  title = "Spearman correlations of outdoor ALAN measures at longest residence",
  file  = "output/fig1_correlation_4_main_exposures.png",
  width = 7, height = 6, txt = 4.5, base = 12
)

# ---- 6. Table: longest vs current residence correlation ----
lon <- vars[grepl("longest", vars, ignore.case = TRUE)]
cur <- sapply(lon, function(v) {
  target_key <- sub("longest", "current", key_of(v))
  m <- vars[key_of(vars) == target_key]
  if (length(m) == 1) m else NA_character_
})
ok <- !is.na(cur)

lc_tab <- data.frame(
  Exposure = sub(" \\(longest\\)", "", lab[lon[ok]]),
  rho = mapply(function(a, b) rho[a, b], lon[ok], cur[ok]),
  n   = mapply(function(a, b) nn[a, b], lon[ok], cur[ok]),
  row.names = NULL
)
print(lc_tab)

lc_word <- lc_tab %>%
  mutate(rho = sprintf("%.2f", rho),
         n   = format(n, big.mark = ","))

lc_ft <- flextable(lc_word) %>%
  set_header_labels(Exposure = "Exposure",
                    rho = "Spearman \u03C1",
                    n = "N") %>%
  theme_booktabs() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 10, part = "all") %>%
  bold(part = "header") %>%
  align(j = 2:3, align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  add_footer_lines(paste("Spearman correlation between the value at the",
                         "longest residence and the value at the current",
                         "residence for each light variable.")) %>%
  fontsize(size = 8, part = "footer") %>%
  autofit()

lc_doc <- read_docx() %>%
  body_add_par("Table. Correlation between longest- and current-residence outdoor light variables",
               style = "Normal") %>%
  body_add_flextable(lc_ft)

print(lc_doc, target = "output/table_longest_vs_current_correlation.docx")

# ---- 7. Figure 3: full matrix without duplicated melanopic variables ----
keep <- !grepl("^mel(bg|gr)(longest|current)$", key_of(vars))
vars16 <- vars[keep]
n_long <- sum(grepl("longest", vars16, ignore.case = TRUE))

fig3 <- plot_heatmap(
  rho[vars16, vars16], lab,
  title = "Spearman correlations: outdoor light variables (longest | current residence)",
  file  = "output/fig3_correlation_full_matrix.png",
  width = 13, height = 11, txt = 3, split_at = n_long
)

fig1
fig3