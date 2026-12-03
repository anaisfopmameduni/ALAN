# ============================================================
# Table 2A/2B alternative: OUTDOOR ALAN in tertiles
#
# Exposure: tertiles of ms_gr_longest (GR-channel MSI,
# longest residence), created within this script.
#
# Outputs:
#   output/Table2A_outdoor_ALAN_tertiles_obesity.docx
#   output/Table2B_outdoor_ALAN_tertiles_diabetes.docx
#   output/table2_outdoor_ALAN_tertiles_results.csv
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

tertile_labels <- c(
  "Lowest tertile",
  "Middle tertile",
  "Highest tertile"
)

demographic_covariates <- c(
  "age_years", "sex", "centre", "education", "socioeconomic_score"
)

lifestyle_covariates <- c(
  demographic_covariates, "smoking_status", "physical_activity"
)

environmental_covariates <- c(lifestyle_covariates, "uvi")

sleep_covariates <- c(
  environmental_covariates, "simplified_healthy_sleep_group"
)

main_model_sets <- list(
  Crude = character(0),
  Model1 = demographic_covariates,
  Model2 = lifestyle_covariates,
  Model3 = environmental_covariates
)

numeric_codes <- function(x, variable) {
  if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
  if (is.factor(x)) x <- as.character(x)
  original <- x
  result <- suppressWarnings(as.numeric(x))
  if (any(!is.na(original) & is.na(result))) {
    stop(variable, " contains non-numeric labels.")
  }
  if (any(!is.na(result) & !is.finite(result))) {
    stop(variable, " contains non-finite values.")
  }
  result
}

missing_category <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "9"] <- "Missing"
  observed <- sort(setdiff(unique(x), "Missing"))
  factor(x, levels = c(observed, "Missing"))
}

# Create tertiles from the continuous outdoor MSI variable
outdoor_dat <- outdoor_dat %>%
  mutate(
    outdoor_alan_tertile = dplyr::ntile(ms_gr_longest, 3),
    outdoor_alan_tertile = factor(
      outdoor_alan_tertile,
      levels = 1:3,
      labels = tertile_labels
    )
  )

stopifnot(
  all(outdoor_dat$outdoor_alan_tertile %in% tertile_labels |
        is.na(outdoor_dat$outdoor_alan_tertile))
)

prepare_tertile_data <- function(dat) {
  required <- unique(c(
    "participant_id",
    "obesity_status",
    "diabetes_binary",
    environmental_covariates,
    "simplified_healthy_sleep_group",
    "outdoor_alan_tertile"
  ))
  
  missing_vars <- setdiff(required, names(dat))
  if (length(missing_vars) > 0) {
    stop("Missing variables: ", paste(missing_vars, collapse = ", "))
  }
  
  for (variable in setdiff(required, "participant_id")) {
    dat[[variable]] <- numeric_codes(dat[[variable]], variable)
  }
  
  dat %>%
    mutate(
      sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
      centre = factor(centre),
      education = factor(
        education,
        levels = 1:4,
        labels = c(
          "Less than primary school",
          "Primary school",
          "Secondary school",
          "University"
        )
      ),
      socioeconomic_score = missing_category(socioeconomic_score),
      smoking_status = missing_category(smoking_status),
      physical_activity = missing_category(physical_activity),
      simplified_healthy_sleep_group = factor(
        simplified_healthy_sleep_group,
        levels = c(0, 1, 2),
        labels = c(
          "Optimal sleep",
          "Slightly unhealthy sleep",
          "Unhealthy sleep"
        )
      ),
      exposure = outdoor_alan_tertile
    )
}

outdoor_model_dat <- prepare_tertile_data(outdoor_dat)

make_analysis_sample <- function(dat, outcome, covariates) {
  required <- unique(c(outcome, "exposure", covariates))
  dat[
    complete.cases(dat[, required, drop = FALSE]),
    ,
    drop = FALSE
  ] %>%
    droplevels()
}

fit_model <- function(dat, outcome, covariates, reference) {
  if (nrow(dat) == 0) stop("Analysis sample is empty.")
  if (!setequal(unique(dat[[outcome]]), c(0, 1))) {
    stop(outcome, " must contain both 0 and 1.")
  }
  if (
    nlevels(dat$exposure) < 2 ||
    levels(dat$exposure)[1] != reference
  ) {
    stop("Reference tertile absent or fewer than two tertiles.")
  }
  
  varying <- covariates[
    vapply(dat[covariates], function(x) length(unique(x)) > 1, logical(1))
  ]
  
  formula <- reformulate(
    c("exposure", varying),
    response = outcome
  )
  
  factor_variables <- c("exposure", varying)
  factor_variables <- factor_variables[
    vapply(dat[factor_variables], is.factor, logical(1))
  ]
  
  contrasts <- setNames(
    rep(list("contr.treatment"), length(factor_variables)),
    factor_variables
  )
  
  glm(
    formula,
    data = dat,
    family = binomial(link = "logit"),
    contrasts = contrasts,
    na.action = na.fail
  )
}

extract_results <- function(model, labels) {
  beta <- coef(model)
  se <- sqrt(diag(vcov(model)))
  z <- qnorm(0.975)
  
  levels <- model$xlevels$exposure
  coefficient_names <- paste0("exposure", levels[-1])
  positions <- match(coefficient_names, names(beta))
  
  if (anyNA(positions)) {
    stop("Could not match exposure coefficients.")
  }
  
  b <- beta[positions]
  standard_error <- se[positions]
  
  result <- data.frame(
    category = labels,
    OR = NA_real_,
    LCI = NA_real_,
    UCI = NA_real_,
    p_value = NA_real_
  )
  
  result$OR[1] <- 1
  result$OR[-1] <- exp(b)
  result$LCI[-1] <- exp(b - z * standard_error)
  result$UCI[-1] <- exp(b + z * standard_error)
  result$p_value[-1] <- 2 * pnorm(-abs(b / standard_error))
  
  result
}

format_or_ci <- function(or, lci, uci, reference) {
  result <- rep("Not estimable", length(or))
  valid <- is.finite(or) & is.finite(lci) & is.finite(uci)
  result[valid] <- sprintf(
    "%.2f (%.2f, %.2f)",
    or[valid], lci[valid], uci[valid]
  )
  result[reference] <- "1.00 (ref)"
  result
}

count_outcomes <- function(dat, outcome, labels) {
  counts <- dat %>%
    group_by(exposure, .drop = FALSE) %>%
    summarise(
      N = n(),
      cases = sum(.data[[outcome]] == 1),
      noncases = sum(.data[[outcome]] == 0),
      .groups = "drop"
    ) %>%
    mutate(category = as.character(exposure)) %>%
    select(-exposure)
  
  data.frame(category = labels) %>%
    left_join(counts, by = "category") %>%
    mutate(
      across(c(N, cases, noncases), ~ replace_na(.x, 0L)),
      cases_display = if_else(
        N > 0,
        sprintf("%d (%.1f%%)", cases, 100 * cases / N),
        "0 (NA)"
      ),
      noncases_display = if_else(
        N > 0,
        sprintf("%d (%.1f%%)", noncases, 100 * noncases / N),
        "0 (NA)"
      )
    )
}

run_tertile_analysis <- function(dat, outcome, outcome_label) {
  main_sample <- make_analysis_sample(
    dat,
    outcome = outcome,
    covariates = environmental_covariates
  )
  
  sleep_sample <- make_analysis_sample(
    main_sample,
    outcome = outcome,
    covariates = sleep_covariates
  )
  
  models <- lapply(main_model_sets, function(covariates) {
    fit_model(
      main_sample,
      outcome = outcome,
      covariates = covariates,
      reference = tertile_labels[1]
    )
  })
  
  models$Model4 <- fit_model(
    sleep_sample,
    outcome = outcome,
    covariates = sleep_covariates,
    reference = tertile_labels[1]
  )
  
  models$Model3_sleep_sample <- fit_model(
    sleep_sample,
    outcome = outcome,
    covariates = environmental_covariates,
    reference = tertile_labels[1]
  )
  
  main_counts <- count_outcomes(main_sample, outcome, tertile_labels)
  sleep_counts <- count_outcomes(sleep_sample, outcome, tertile_labels)
  
  results <- bind_rows(lapply(names(models), function(model_name) {
    extract_results(models[[model_name]], tertile_labels) %>%
      mutate(
        outcome = outcome_label,
        model = model_name,
        sample = if_else(
          model_name %in% c("Model4", "Model3_sleep_sample"),
          "Sleep-complete",
          "Main"
        ),
        model_N = nobs(models[[model_name]]),
        .before = 1
      )
  }))
  
  estimates <- results %>%
    filter(model != "Model3_sleep_sample") %>%
    mutate(
      estimate = format_or_ci(
        OR, LCI, UCI,
        category == tertile_labels[1]
      )
    ) %>%
    select(category, model, estimate) %>%
    pivot_wider(names_from = model, values_from = estimate)
  
  display <- main_counts %>%
    select(
      category,
      main_cases = cases_display,
      main_noncases = noncases_display
    ) %>%
    left_join(estimates, by = "category") %>%
    left_join(
      sleep_counts %>%
        select(
          category,
          sleep_cases = cases_display,
          sleep_noncases = noncases_display
        ),
      by = "category"
    )
  
  list(
    outcome = outcome_label,
    results = results,
    display = display
  )
}

outcomes <- c(
  obesity_status = "Obesity",
  diabetes_binary = "Diabetes"
)

analyses <- lapply(names(outcomes), function(outcome) {
  run_tertile_analysis(
    outdoor_model_dat,
    outcome = outcome,
    outcome_label = unname(outcomes[outcome])
  )
})

names(analyses) <- unname(outcomes)

all_results <- bind_rows(lapply(analyses, function(x) x$results))

write.csv(
  all_results,
  "output/table2_outdoor_ALAN_tertiles_results.csv",
  row.names = FALSE
)

make_word_table <- function(dat, title) {
  notes <- c(
    "Outdoor ALAN is categorised into tertiles of continuous",
    "GR-channel MSI at longest residence (ms_gr_longest).",
    "Crude: outdoor ALAN tertile only.",
    "Model 1: + age, sex, centre, education and SES.",
    "Model 2: Model 1 + smoking and physical activity.",
    "Model 3: Model 2 + continuous UVI.",
    "Model 4: Model 3 + grouped SHSS.",
    "Main-sample counts apply to Crude through Model 3.",
    "Model 4 counts use participants with non-missing SHSS.",
    "OR = odds ratio; CI = Wald 95% confidence interval."
  )
  
  ft <- flextable(dat)
  
  ft <- set_header_labels(
    ft,
    category = "Outdoor ALAN tertile",
    main_cases = "Cases\nn (%)",
    main_noncases = "Non-cases\nn (%)",
    Crude = "Crude",
    Model1 = "Model 1",
    Model2 = "Model 2",
    Model3 = "Model 3",
    Model4 = "Model 4\n+ SHSS",
    sleep_cases = "Cases\nn (%)",
    sleep_noncases = "Non-cases\nn (%)"
  )
  
  ft <- add_header_row(
    ft,
    values = c(
      "",
      "Main sample",
      "OR (95% CI)",
      "Model 4 sample"
    ),
    colwidths = c(1, 2, 5, 2)
  )
  
  ft %>%
    theme_booktabs() %>%
    font(fontname = "Arial", part = "all") %>%
    fontsize(size = 7.5, part = "all") %>%
    bold(part = "header") %>%
    align(j = 2:ncol(dat), align = "center", part = "all") %>%
    align(j = "category", align = "left", part = "all") %>%
    valign(valign = "center", part = "all") %>%
    padding(padding = 3, part = "all") %>%
    add_footer_lines(values = notes) %>%
    fontsize(size = 7, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
}

landscape_section <- officer::prop_section(
  page_size = officer::page_size(
    orient = "landscape",
    width = 8.27,
    height = 11.69
  ),
  page_margins = officer::page_mar(
    top = 0.5,
    bottom = 0.5,
    left = 0.4,
    right = 0.4
  )
)

export_table <- function(analysis, table_label, file_name) {
  table <- make_word_table(analysis$display, table_label)
  
  doc <- officer::read_docx()
  doc <- officer::body_set_default_section(doc, landscape_section)
  doc <- officer::body_add_par(doc, table_label, style = "Normal")
  doc <- flextable::body_add_flextable(doc, value = table)
  
  print(doc, target = file_name)
  table
}

table2a_tertiles <- export_table(
  analyses$Obesity,
  "Table 2A alternative. Outdoor ALAN tertiles and obesity",
  "output/Table2A_outdoor_ALAN_tertiles_obesity.docx"
)

table2b_tertiles <- export_table(
  analyses$Diabetes,
  "Table 2B alternative. Outdoor ALAN tertiles and diabetes",
  "output/Table2B_outdoor_ALAN_tertiles_diabetes.docx"
)

table2a_tertiles
table2b_tertiles