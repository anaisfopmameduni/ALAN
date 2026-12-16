# ============================================================
# GAMs: continuous outdoor ALAN (longest residence) and
# obesity / diabetes, for four exposures
#
# Model 3 covariates (same as Table 2): age, sex, centre, education;
# smoking, WCRF score without BMI component, continuous UVI; SHSS.
# Each exposure standardised (per SD) within its analysis sample.
# Reference for the curve: mean exposure (0 SD).
# ============================================================

library(dplyr)
library(haven)
library(mgcv)
library(ggplot2)

outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

outcomes <- c(
  obesity_status  = "Obesity",
  diabetes_binary = "Diabetes"
)

covariates <- c(
  "age_years", "sex", "centre", "education",
  "smoking_status", "score_WCRF_dietary_nobmi", "uvi",
  "simplified_healthy_sleep_score"
)
stopifnot(all(covariates %in% names(outdoor_dat)))

# Exposures: label = candidate variable names (first one found is used)
exposure_candidates <- list(
  "MSI-GR"                 = c("ms_gr_longest"),
  "MSI impact-GR"          = c("impaired_ms_gr_longest"),
  "Visual light-GR"        = c("vlggr_longest"),
  "Visual light impact-GR" = c("impvlggr_longest")
)

exposures <- c()
for (lab in names(exposure_candidates)) {
  found <- intersect(exposure_candidates[[lab]], names(outdoor_dat))
  if (length(found) == 0) {
    warning("Skipping '", lab, "': none of ",
            paste(exposure_candidates[[lab]], collapse = ", "),
            " found in outdoor_dat.")
  } else {
    exposures[found[1]] <- lab
  }
}
stopifnot(length(exposures) > 0)
print(exposures)

# ------------------------------------------------------------
# Prepare variables (same coding as Table 2)
# ------------------------------------------------------------

to_num <- function(x) {
  if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
  as.numeric(as.character(x))
}

missing_category <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "9"] <- "Missing"
  factor(x, levels = c(sort(setdiff(unique(x), "Missing")), "Missing"))
}

dat <- outdoor_dat %>%
  mutate(
    obesity_status  = to_num(obesity_status),
    diabetes_binary = to_num(diabetes_binary),
    age_years       = to_num(age_years),
    uvi             = to_num(uvi),
    score_WCRF_dietary_nobmi       = to_num(score_WCRF_dietary_nobmi),
    simplified_healthy_sleep_score = to_num(simplified_healthy_sleep_score),
    sex = factor(to_num(sex), levels = c(1, 2),
                 labels = c("Male", "Female")),
    centre = factor(to_num(centre)),
    education = factor(
      to_num(education), levels = 1:4,
      labels = c("Less than primary school", "Primary school",
                 "Secondary school", "University")
    ),
    smoking_status = missing_category(to_num(smoking_status))
  )

# ------------------------------------------------------------
# Fit GAM and linear comparison for one outcome and exposure
# ------------------------------------------------------------

fit_gam <- function(dat, outcome, exposure) {
  d0 <- dat
  d0$msi <- to_num(d0[[exposure]])
  
  needed <- c(outcome, "msi", covariates)
  d <- d0[complete.cases(d0[, needed]), ] %>% droplevels()
  
  d$msi_sd <- (d$msi - mean(d$msi)) / sd(d$msi)
  
  rhs <- paste(covariates, collapse = " + ")
  f_gam <- as.formula(paste0(outcome, " ~ s(msi_sd, k = 5) + ", rhs))
  f_lin <- as.formula(paste0(outcome, " ~ msi_sd + ", rhs))
  
  list(
    data   = d,
    gam    = gam(f_gam, data = d, family = binomial, method = "REML"),
    linear = gam(f_lin, data = d, family = binomial, method = "REML")
  )
}

reference_row <- function(d) {
  ref <- d[1, covariates, drop = FALSE]
  for (v in covariates) {
    if (is.numeric(d[[v]])) {
      ref[[v]] <- median(d[[v]])
    } else {
      mode_level <- names(which.max(table(d[[v]])))
      ref[[v]] <- factor(mode_level, levels = levels(d[[v]]))
    }
  }
  ref
}

curve_data <- function(res, outcome_label) {
  d <- res$data
  ref <- reference_row(d)
  
  grid_x <- seq(quantile(d$msi_sd, 0.01), quantile(d$msi_sd, 0.99),
                length.out = 100)
  
  newdata <- ref[rep(1, length(grid_x) + 1), , drop = FALSE]
  newdata$msi_sd <- c(0, grid_x)   # first row = reference (0 SD)
  
  Xp <- predict(res$gam, newdata = newdata, type = "lpmatrix")
  D  <- sweep(Xp[-1, , drop = FALSE], 2, Xp[1, ])
  
  fit <- as.vector(D %*% coef(res$gam))
  se  <- sqrt(rowSums((D %*% vcov(res$gam)) * D))
  
  data.frame(
    outcome = outcome_label,
    msi_sd = grid_x,
    OR  = exp(fit),
    LCI = exp(fit - 1.96 * se),
    UCI = exp(fit + 1.96 * se)
  )
}

# ------------------------------------------------------------
# Run all exposures x outcomes
# ------------------------------------------------------------

curves_list <- list()
rugs_list   <- list()

summary_list <- list()

for (ex in names(exposures)) {
  
  results <- lapply(names(outcomes), function(o) fit_gam(dat, o, ex))
  names(results) <- names(outcomes)
  
  cat("\n#############", exposures[[ex]], "(", ex, ") #############\n")
  
  for (o in names(results)) {
    r <- results[[o]]
    cat("\n=========", outcomes[[o]], "=========\n")
    cat("N =", nrow(r$data), "\n")
    print(summary(r$gam)$s.table)
    
    b  <- coef(r$linear)["msi_sd"]
    se <- sqrt(vcov(r$linear)["msi_sd", "msi_sd"])
    cmp <- anova(r$linear, r$gam, test = "Chisq")
    print(cmp)
    
    summary_list[[paste(ex, o)]] <- data.frame(
      exposure = exposures[[ex]],
      variable = ex,
      outcome  = outcomes[[o]],
      N        = nrow(r$data),
      edf      = summary(r$gam)$s.table[1, "edf"],
      p_smooth = summary(r$gam)$s.table[1, "p-value"],
      OR_per_SD = exp(b),
      LCI       = exp(b - 1.96 * se),
      UCI       = exp(b + 1.96 * se),
      p_linear  = summary(r$linear)$p.table["msi_sd", 4],
      p_nonlinearity = cmp[2, "Pr(>Chi)"]
    )
  }
  
  curves_list[[ex]] <- bind_rows(lapply(names(results), function(o) {
    curve_data(results[[o]], outcomes[[o]])
  })) %>% mutate(exposure = exposures[[ex]])
  
  rugs_list[[ex]] <- bind_rows(lapply(names(results), function(o) {
    data.frame(outcome = outcomes[[o]], msi_sd = results[[o]]$data$msi_sd)
  })) %>% mutate(exposure = exposures[[ex]])
}


exp_levels <- unname(exposures)

all_curves <- bind_rows(curves_list) %>%
  mutate(exposure = factor(exposure, levels = exp_levels),
         outcome  = factor(outcome, levels = unname(outcomes)))
all_rugs <- bind_rows(rugs_list) %>%
  mutate(exposure = factor(exposure, levels = exp_levels),
         outcome  = factor(outcome, levels = unname(outcomes)))

p_grid <- ggplot(all_curves, aes(msi_sd, OR)) +
  geom_ribbon(aes(ymin = LCI, ymax = UCI), alpha = 0.2) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_rug(data = all_rugs, aes(x = msi_sd), inherit.aes = FALSE,
           alpha = 0.15, sides = "b") +
  scale_y_log10() +
  facet_wrap(~ exposure + outcome, ncol = length(outcomes),
             scales = "free", labeller = label_value) +
  labs(
    x = "Outdoor ALAN at longest residence (SD units; 0 = mean)",
    y = "Odds ratio (95% CI), log scale",
    title = "Outdoor ALAN (Model 3): GAM curves"
  ) +
  theme_bw(base_family = "Arial") +
  theme(strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"))

ggsave("output/GAM_all_exposures.png", p_grid,
       width = 9, height = 2.8 * length(exposures) + 0.6, dpi = 300)
ggsave("output/GAM_all_exposures.pdf", p_grid,
       width = 9, height = 2.8 * length(exposures) + 0.6,
       device = cairo_pdf)

p_grid

gam_summary <- bind_rows(summary_list)
write.csv(gam_summary, "output/GAM_summary_all_exposures.csv", row.names = FALSE)
gam_summary

# make summary table into word format
library(dplyr)
library(flextable)
library(officer)

gam <- read.csv("output/GAM_summary_all_exposures.csv")

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

tab <- gam %>%
  mutate(
    Exposure = factor(exposure,
                      levels = c("MSI-GR", "MSI impact-GR",
                                 "Visual light-GR", "Visual light impact-GR")),
    Outcome  = factor(outcome, levels = c("Obesity", "Diabetes")),
    `OR per SD (95% CI)` = sprintf("%.2f (%.2f\u2013%.2f)", OR_per_SD, LCI, UCI),
    `P linear` = fmt_p(p_linear),
    edf_txt = sprintf("%.2f", edf),
    # edf ~1 means a straight line; the non-linearity test is not informative
    `P non-linearity` = ifelse(edf < 1.05, "\u2013", fmt_p(p_nonlinearity))
  ) %>%
  arrange(Exposure, Outcome) %>%
  transmute(
    Exposure = as.character(Exposure),
    Outcome  = as.character(Outcome),
    N, EDF = edf_txt,
    `OR per SD (95% CI)`, `P linear`, `P non-linearity`
  )

ft <- flextable(tab) %>%
  merge_v(j = "Exposure") %>%
  theme_booktabs() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 8, part = "all") %>%
  bold(part = "header") %>%
  align(j = 3:7, align = "center", part = "all") %>%
  valign(j = 1, valign = "top") %>%
  add_footer_lines(c(
    "GAM, generalised additive model with a penalised smooth for continuous outdoor ALAN at the longest residence (k = 5, REML), standardised per SD; Model 3 covariates (age, sex, centre, education, smoking, WCRF score without BMI component, UVI, SHSS).",
    "EDF, effective degrees of freedom (about 1 = linear). OR, odds ratio; CI, Wald 95% confidence interval.",
    "P non-linearity: GAM vs linear model; shown as \u2013 when EDF is about 1 (curve linear, test not informative)."
  )) %>%
  fontsize(size = 7, part = "footer") %>%
  autofit()

doc <- read_docx() %>%
  body_add_par("Table S1. Generalised additive models of outdoor ALAN and obesity or diabetes", style = "Normal") %>%
  body_add_flextable(ft)

print(doc, target = "output/Table_S1_GAM_summary.docx")