# ============================================================
# Step 2: Multiple imputation
# ============================================================
library(dplyr)
library(haven)
library(mice)

dir.create("data/imputed", recursive = TRUE, showWarnings = FALSE)

M      <- 20
MAXIT  <- 10
SEED   <- 2026

# Variables imputed (UVI only has missing values in the indoor sample)
impute_vars <- c("simplified_healthy_sleep_score",
                 "score_WCRF_dietary_nobmi",
                 "uvi")

# Predictors in every imputation model (plus exposure and outcome, added below)
base_predictors <- c("age_years", "sex", "centre", "education", "smoking_status")

# Categorical variables to treat as factors during imputation
factor_vars <- c("sex", "centre", "education", "smoking_status")

outcomes <- c("obesity_status", "diabetes_binary")

# Exposures per sample: name = variable, value = TRUE if categorical
exposure_sets <- list(
  indoor  = c(indoor_alan = TRUE),
  outdoor = c(ms_gr_longest = FALSE,
              impaired_ms_gr_longest = FALSE,
              vlggr_longest = FALSE,
              impvlggr_longest = FALSE)
)

inputs <- list(
  indoor  = readRDS("data/mi_input_indoor.rds"),
  outdoor = readRDS("data/mi_input_outdoor.rds")
)

# ---- Imputation function ------------------------------------
run_imputation <- function(dat, exposure, exposure_is_factor, outcome) {
  
  stopifnot(all(c(impute_vars, base_predictors, exposure, outcome) %in% names(dat)))
  
  d <- dat %>%
    haven::zap_labels() %>%
    haven::zap_formats() %>%
    filter(!is.na(.data[[exposure]]), !is.na(.data[[outcome]])) %>%
    mutate(
      across(where(is.character), factor),
      across(all_of(c(factor_vars, outcome)), factor),
      across(all_of(exposure), if (exposure_is_factor) factor else identity)
    )
  
  # standardised copy of numeric exposures, used only as predictor
  exposure_pred <- exposure
  if (!exposure_is_factor) {
    d$exposure_z <- as.numeric(scale(d[[exposure]]))
    exposure_pred <- "exposure_z"
  }
  
  # Only impute variables that actually have missing values
  to_impute <- impute_vars[sapply(d[impute_vars], \(x) anyNA(x))]
  
  meth <- make.method(d)
  meth[] <- ""
  meth[to_impute] <- "pmm"
  
  # Predictor matrix: only the analysis variables, nothing else
  predictors <- c(base_predictors, exposure_pred, outcome, impute_vars)
  pm <- make.predictorMatrix(d)
  pm[,] <- 0
  for (v in to_impute) {
    pm[v, setdiff(predictors, v)] <- 1
  }
  
  imp <- mice(d, m = M, maxit = MAXIT, method = meth,
              predictorMatrix = pm, seed = SEED, printFlag = FALSE)
  
  list(
    imp = imp,
    n = nrow(d),
    n_missing = sapply(d[impute_vars], \(x) sum(is.na(x))),
    events = imp$loggedEvents
  )
}

# ---- Run for every sample, exposure and outcome -------------
summary_log <- list()

for (sample in names(exposure_sets)) {
  for (exposure in names(exposure_sets[[sample]])) {
    for (outcome in outcomes) {
      
      message("Imputing: ", sample, " | ", exposure, " | ", outcome)
      
      res <- run_imputation(
        dat = inputs[[sample]],
        exposure = exposure,
        exposure_is_factor = exposure_sets[[sample]][[exposure]],
        outcome = outcome
      )
      
      saveRDS(res$imp,
              sprintf("data/imputed/mids_%s_%s_%s.rds", sample, exposure, outcome))
      
      summary_log[[length(summary_log) + 1]] <- data.frame(
        sample = sample, exposure = exposure, outcome = outcome,
        n = res$n,
        missing_SHSS = res$n_missing["simplified_healthy_sleep_score"],
        missing_WCRF = res$n_missing["score_WCRF_dietary_nobmi"],
        missing_UVI  = res$n_missing["uvi"],
        logged_events = if (is.null(res$events)) 0 else nrow(res$events),
        row.names = NULL
      )
    }
  }
}

imputation_summary <- bind_rows(summary_log)
print(imputation_summary)
write.csv(imputation_summary, "output/imputation_summary.csv", row.names = FALSE)