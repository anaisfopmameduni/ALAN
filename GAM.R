# ============================================================
# GAM: continuous outdoor ALAN (MSI) and obesity / diabetes
#
# Model 3 covariates: age, sex, centre, education, SES,
# smoking, physical activity, UVI.
# Exposure: continuous ms_gr_longest, standardised (per SD).
# Reference for the curve: mean exposure (0 SD).
# ============================================================

library(dplyr)
library(haven)
library(mgcv)
library(ggplot2)

outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

outcomes <- c(
  obesity_status = "Obesity",
  diabetes_binary = "Diabetes"
)

covariates <- c(
  "age_years", "sex", "centre", "education",
  "socioeconomic_score", "smoking_status",
  "physical_activity", "uvi"
)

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
    msi             = to_num(ms_gr_longest),
    sex = factor(to_num(sex), levels = c(1, 2),
                 labels = c("Male", "Female")),
    centre = factor(to_num(centre)),
    education = factor(
      to_num(education), levels = 1:4,
      labels = c("Less than primary school", "Primary school",
                 "Secondary school", "University")
    ),
    socioeconomic_score = missing_category(to_num(socioeconomic_score)),
    smoking_status      = missing_category(to_num(smoking_status)),
    physical_activity   = missing_category(to_num(physical_activity))
  )

# ------------------------------------------------------------
# Fit GAM and linear comparison for one outcome
# ------------------------------------------------------------

fit_gam <- function(dat, outcome) {
  needed <- c(outcome, "msi", covariates)
  d <- dat[complete.cases(dat[, needed]), ] %>% droplevels()
  
  # Standardise within the analysis sample
  msi_mean <- mean(d$msi)
  msi_sd   <- sd(d$msi)
  d$msi_sd <- (d$msi - msi_mean) / msi_sd
  
  rhs <- paste(covariates, collapse = " + ")
  
  f_gam <- as.formula(paste0(outcome, " ~ s(msi_sd, k = 5) + ", rhs))
  f_lin <- as.formula(paste0(outcome, " ~ msi_sd + ", rhs))
  
  gam_fit <- gam(f_gam, data = d, family = binomial, method = "REML")
  lin_fit <- gam(f_lin, data = d, family = binomial, method = "REML")
  
  list(data = d, gam = gam_fit, linear = lin_fit)
}

results <- lapply(names(outcomes), function(o) fit_gam(dat, o))
names(results) <- names(outcomes)

# ------------------------------------------------------------
# Summaries: smooth-term test, edf and linear vs GAM
# ------------------------------------------------------------

for (o in names(results)) {
  cat("\n=========", outcomes[[o]], "=========\n")
  cat("N =", nrow(results[[o]]$data), "\n")
  
  print(summary(results[[o]]$gam)$s.table)
  # edf close to 1 suggests an approximately linear shape
  
  cat("\nLinear OR per 1 SD:\n")
  b <- coef(results[[o]]$linear)["msi_sd"]
  se <- sqrt(vcov(results[[o]]$linear)["msi_sd", "msi_sd"])
  print(round(exp(c(OR = b, LCI = b - 1.96 * se, UCI = b + 1.96 * se)), 2))
  cat("p =", signif(summary(results[[o]]$linear)$p.table["msi_sd", 4], 3), "\n")
  
  cat("\nNon-linearity: GAM vs linear (chi-squared test)\n")
  print(anova(results[[o]]$linear, results[[o]]$gam, test = "Chisq"))
}

# ------------------------------------------------------------
# OR curve relative to the mean (0 SD), other covariates fixed
# ------------------------------------------------------------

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
  
  grid_x <- seq(
    quantile(d$msi_sd, 0.01),
    quantile(d$msi_sd, 0.99),
    length.out = 100
  )
  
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

curves <- bind_rows(lapply(names(results), function(o) {
  curve_data(results[[o]], outcomes[[o]])
}))

rugs <- bind_rows(lapply(names(results), function(o) {
  data.frame(outcome = outcomes[[o]], msi_sd = results[[o]]$data$msi_sd)
}))

p <- ggplot(curves, aes(msi_sd, OR)) +
  geom_ribbon(aes(ymin = LCI, ymax = UCI), alpha = 0.2) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_rug(data = rugs, aes(x = msi_sd), inherit.aes = FALSE,
           alpha = 0.15, sides = "b") +
  scale_y_log10() +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(
    x = "Outdoor ALAN (MSI, SD units; 0 = mean)",
    y = "Odds ratio (95% CI), log scale",
    title = "Exposure-response of outdoor ALAN (Model 3)"
  ) +
  theme_bw(base_family = "Arial")

ggsave(
  "output/GAM_outdoor_ALAN.png", p,
  width = 9, height = 4.5, dpi = 300
)

p