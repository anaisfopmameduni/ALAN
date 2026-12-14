# ============================================================
# Table 4: Indoor ALAN, Model 3 stratified by sex, chronotype and city
#
# Outcomes: obesity and diabetes, analysed separately
#
# Adjustment:
# age, sex, centre, education, SES, smoking,
# physical activity and continuous UVI.
#
# Sex is omitted within sex strata.
# Centre is omitted within city strata.
# Chronotype is used for stratification, not added as a covariate.
#
# P interaction (LRT of exposure x stratifier) is computed and saved
# to CSV, but not shown in the table; it is summarised in a note.
#
# Outputs:
#   output/Table3_stratified_indoor_ALAN.docx
#   output/table3_indoor_numeric_results.csv
#   output/table3_indoor_interaction_tests.csv
#   output/forest_table3_indoor_<outcome>.png
#   output/forest_table3_indoor.pdf
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

indoor_dat <- readRDS("data/cleaned_analysis_data_indoor.rds")

dir.create("output", recursive = TRUE, showWarnings = FALSE)

exposure_labels <- c("Total darkness", "Almost dark", "Tenuous", "Bright")

model3_covariates <- c(
  "age_years", "sex", "centre", "education", "smoking_status",
  "score_WCRF_dietary_nobmi", "uvi", "simplified_healthy_sleep_score"
)

outcomes <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

numeric_codes <- function(x, variable) {
  if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
  if (is.factor(x)) x <- as.character(x)
  original <- x
  result <- suppressWarnings(as.numeric(x))
  if (any(!is.na(original) & is.na(result)))
    stop(variable, " contains non-numeric labels.")
  if (any(!is.na(result) & !is.finite(result)))
    stop(variable, " contains non-finite values.")
  result
}

check_codes <- function(x, allowed, variable) {
  unexpected <- setdiff(unique(x[!is.na(x)]), allowed)
  if (length(unexpected) > 0)
    stop("Unexpected codes in ", variable, ": ",
         paste(unexpected, collapse = ", "))
}

missing_category <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "9"] <- "Missing"
  factor(x, levels = c(sort(setdiff(unique(x), "Missing")), "Missing"))
}

identify_city <- function(x) {
  if (inherits(x, "haven_labelled")) x <- haven::as_factor(x, levels = "default")
  x <- trimws(tolower(as.character(x)))
  city <- case_when(
    x %in% c("bcn", "barcelona") ~ "Barcelona",
    x %in% c("mad", "madrid")    ~ "Madrid",
    TRUE ~ NA_character_
  )
  if (!all(c("Barcelona", "Madrid") %in% city))
    stop("Could not identify both Barcelona and Madrid from area. ",
         "Observed values: ", paste(sort(unique(x)), collapse = ", "),
         ". Update identify_city() using the actual area labels.")
  factor(city, levels = c("Barcelona", "Madrid"))
}

# ------------------------------------------------------------
# Prepare variables using Table 2 coding
# ------------------------------------------------------------

prepare_table3_data <- function(dat, exposure_variable, labels) {
  required <- unique(c("participant_id", names(outcomes), model3_covariates,
                       "chronotype_3", "area", exposure_variable))
  
  missing_vars <- setdiff(required, names(dat))
  if (length(missing_vars) > 0)
    stop("Required variables not found: ", paste(missing_vars, collapse = ", "))
  
  if (anyNA(dat$participant_id) || anyDuplicated(dat$participant_id) > 0)
    stop("participant_id must be non-missing and unique.")
  
  dat$city <- identify_city(dat$area)
  
  numeric_vars <- setdiff(required, c("participant_id", "area"))
  for (variable in numeric_vars)
    dat[[variable]] <- numeric_codes(dat[[variable]], variable)
  
  check_codes(dat$obesity_status, c(0, 1), "obesity_status")
  check_codes(dat$diabetes_binary, c(0, 1), "diabetes_binary")
  check_codes(dat$sex, c(1, 2), "sex")
  check_codes(dat$education, 1:4, "education")
  check_codes(dat$chronotype_3, 1:3, "chronotype_3")
  check_codes(dat[[exposure_variable]], seq_along(labels), exposure_variable)
  
  dat %>%
    mutate(
      exposure = factor(.data[[exposure_variable]],
                        levels = seq_along(labels), labels = labels),
      sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
      centre = factor(centre),
      education = factor(education, levels = 1:4,
                         labels = c("Less than primary school",
                                    "Primary school", "Secondary school",
                                    "University")),
      smoking_status = missing_category(smoking_status),
      chronotype = factor(chronotype_3, levels = 1:3,
                          labels = c("Morning", "Intermediate", "Evening"))
    )
}

indoor_model_dat <- prepare_table3_data(indoor_dat, "indoor_alan", exposure_labels)

# ------------------------------------------------------------
# Stratification specifications
# ------------------------------------------------------------

stratifications <- list(
  Sex = list(variable = "sex", levels = c("Male", "Female"), omit = "sex"),
  Chronotype = list(variable = "chronotype",
                    levels = c("Morning", "Intermediate", "Evening"),
                    omit = character(0)),
  City = list(variable = "city", levels = c("Barcelona", "Madrid"),
              omit = "centre")
)

# ------------------------------------------------------------
# Fit one subgroup model
# ------------------------------------------------------------

fit_subgroup <- function(dat, outcome, covariates, context) {
  if (nrow(dat) == 0) stop("Empty analysis sample: ", context)
  if (!setequal(unique(dat[[outcome]]), c(0, 1)))
    stop("Both cases and non-cases are required: ", context)
  if (!(exposure_labels[1] %in% as.character(dat$exposure)))
    stop("Reference exposure category is absent: ", context)
  if (nlevels(dat$exposure) < 2)
    stop("Fewer than two exposure categories: ", context)
  
  varying <- covariates[vapply(dat[covariates],
                               function(x) length(unique(x)) > 1, logical(1))]
  omitted <- setdiff(covariates, varying)
  if (length(omitted) > 0)
    warning(context, ": constant covariates omitted: ",
            paste(omitted, collapse = ", "))
  
  formula <- reformulate(c("exposure", varying), response = outcome)
  
  fv <- c("exposure", varying)
  fv <- fv[vapply(dat[fv], is.factor, logical(1))]
  contrasts <- setNames(rep(list("contr.treatment"), length(fv)), fv)
  
  model <- glm(formula, data = dat, family = binomial(link = "logit"),
               contrasts = contrasts, na.action = na.fail)
  
  if (!model$converged) stop("Model did not converge: ", context)
  if (anyNA(coef(model)))
    stop("Aliased coefficients in ", context,
         ". Inspect this subgroup before reporting results.")
  if (any(fitted(model) < 1e-8 | fitted(model) > 1 - 1e-8))
    warning(context, ": extreme fitted probabilities; inspect for ",
            "separation or sparse data before reporting.")
  model
}

# ------------------------------------------------------------
# Extract exposure ORs and Wald 95% confidence intervals
# ------------------------------------------------------------

extract_results <- function(model, dat, outcome) {
  lv <- model$xlevels$exposure
  beta <- coef(model)
  se <- sqrt(diag(vcov(model)))
  pos <- match(paste0("exposure", lv[-1]), names(beta))
  if (anyNA(pos)) stop("Could not match exposure coefficients.")
  
  z <- qnorm(0.975)
  b <- beta[pos]; s <- se[pos]
  
  estimates <- data.frame(
    category = lv,
    OR  = c(1, exp(b)),
    LCI = c(NA_real_, exp(b - z * s)),
    UCI = c(NA_real_, exp(b + z * s)),
    p_value = c(NA_real_, 2 * pnorm(-abs(b / s)))
  )
  
  counts <- dat %>%
    group_by(exposure) %>%
    summarise(category_N = n(),
              cases = sum(.data[[outcome]] == 1),
              noncases = sum(.data[[outcome]] == 0),
              .groups = "drop") %>%
    transmute(category = as.character(exposure), category_N, cases, noncases)
  
  data.frame(category = exposure_labels) %>%
    left_join(estimates, by = "category") %>%
    left_join(counts, by = "category") %>%
    mutate(across(c(category_N, cases, noncases), ~ replace_na(.x, 0L)))
}

# ------------------------------------------------------------
# Run stratified analyses
# ------------------------------------------------------------

table3_analyses <- list()

for (outcome in names(outcomes)) {
  required_model <- c(outcome, "exposure", model3_covariates)
  
  parent_sample <- indoor_model_dat[
    complete.cases(indoor_model_dat[, required_model, drop = FALSE]), ,
    drop = FALSE
  ]
  
  for (stratification in names(stratifications)) {
    specification <- stratifications[[stratification]]
    
    for (subgroup in specification$levels) {
      subgroup_values <- as.character(parent_sample[[specification$variable]])
      
      subgroup_dat <- parent_sample[
        !is.na(subgroup_values) & subgroup_values == subgroup, , drop = FALSE
      ] %>% droplevels()
      
      covariates <- setdiff(model3_covariates, specification$omit)
      
      context <- paste("Indoor ALAN", outcomes[[outcome]],
                       stratification, subgroup, sep = " / ")
      
      model <- fit_subgroup(subgroup_dat, outcome, covariates, context)
      
      results <- extract_results(model, subgroup_dat, outcome) %>%
        mutate(
          section = "Indoor ALAN",
          outcome = .env$outcomes[[.env$outcome]],
          stratification = .env$stratification,
          subgroup = .env$subgroup,
          model_N = nobs(.env$model),
          .before = 1
        )
      
      key <- paste(outcome, stratification, subgroup, sep = "_")
      
      table3_analyses[[key]] <- list(
        model = model,
        participant_ids = subgroup_dat$participant_id,
        results = results,
        sample_sizes = data.frame(
          section = "Indoor ALAN",
          outcome = outcomes[[outcome]],
          stratification = stratification,
          subgroup = subgroup,
          N = nobs(model),
          cases = sum(subgroup_dat[[outcome]] == 1),
          noncases = sum(subgroup_dat[[outcome]] == 0)
        )
      )
    }
  }
}

table3_numeric_results <- bind_rows(lapply(table3_analyses, function(x) x$results))
table3_sample_sizes    <- bind_rows(lapply(table3_analyses, function(x) x$sample_sizes))

print(table3_sample_sizes, row.names = FALSE)

write.csv(table3_numeric_results, "output/table4_indoor_numeric_results.csv",
          row.names = FALSE)

# ------------------------------------------------------------
# Interaction tests: exposure x stratifier (likelihood-ratio test)
# Computed for reporting in the note; not shown as table columns.
# ------------------------------------------------------------

test_interaction <- function(dat, outcome, specification) {
  mod <- specification$variable
  d <- dat[!is.na(dat[[mod]]), , drop = FALSE] %>% droplevels()
  
  covs <- setdiff(model3_covariates, c(specification$omit, mod))
  covs <- covs[vapply(d[covs], function(x) length(unique(x)) > 1, logical(1))]
  
  m0 <- glm(reformulate(c("exposure", mod, covs), response = outcome),
            data = d, family = binomial)
  m1 <- glm(reformulate(c(paste0("exposure * ", mod), covs), response = outcome),
            data = d, family = binomial)
  
  lrt <- anova(m0, m1, test = "Chisq")
  data.frame(N = nobs(m1), df = lrt$Df[2], p_LRT = lrt$`Pr(>Chi)`[2])
}

interaction_tests <- bind_rows(lapply(names(outcomes), function(outcome) {
  parent <- indoor_model_dat[complete.cases(
    indoor_model_dat[, c(outcome, "exposure", model3_covariates)]), ]
  bind_rows(lapply(names(stratifications), function(s) {
    cbind(outcome = outcomes[[outcome]], stratification = s,
          test_interaction(parent, outcome, stratifications[[s]]))
  }))
})) %>%
  mutate(p_fmt = ifelse(p_LRT < 0.001, "<0.001", sprintf("%.3f", p_LRT)))

print(interaction_tests)

write.csv(interaction_tests, "output/table4_indoor_interaction_tests.csv",
          row.names = FALSE)

any_significant <- any(interaction_tests$p_LRT < 0.05, na.rm = TRUE)
if (any_significant)
  warning("At least one interaction P < 0.05: the 'no significant ",
          "interaction' note is replaced by a placeholder. Revise the text.")

min_p <- min(interaction_tests$p_LRT, na.rm = TRUE)

interaction_note <- if (!any_significant) {
  sprintf(paste("Likelihood-ratio tests of exposure x stratifier (Model 3",
                "covariates) showed no statistically significant interaction",
                "for sex, chronotype or city, for either outcome",
                "(all P >= %.3f); P values are therefore not shown."),
          floor(min_p * 1000) / 1000)
} else {
  "REVISE: at least one interaction P value was < 0.05; see interaction CSV."
}

# ------------------------------------------------------------
# Build display table (no P interaction columns)
# ------------------------------------------------------------

format_estimate <- function(or, lci, uci, reference) {
  result <- rep("Not estimable", length(or))
  valid <- is.finite(or) & is.finite(lci) & is.finite(uci)
  result[valid] <- sprintf("%.2f (%.2f, %.2f)", or[valid], lci[valid], uci[valid])
  result[reference] <- "1.00 (ref)"
  result
}

display_results <- table3_numeric_results %>%
  mutate(estimate = format_estimate(OR, LCI, UCI,
                                    category == exposure_labels[1])) %>%
  select(stratification, subgroup, category, outcome, model_N, estimate) %>%
  pivot_wider(names_from = outcome, values_from = c(model_N, estimate),
              names_glue = "{outcome}_{.value}")

display_order <- bind_rows(lapply(names(stratifications), function(s) {
  expand_grid(stratification = s,
              subgroup = stratifications[[s]]$levels,
              category = exposure_labels)
}))

table3_display <- display_order %>%
  left_join(display_results, by = c("stratification", "subgroup", "category")) %>%
  select(stratification, subgroup, category,
         Obesity_model_N, Obesity_estimate,
         Diabetes_model_N, Diabetes_estimate)

thin <- fp_border(color = "black", width = 0.75)

table3_indoor <- flextable(table3_display) %>%
  set_header_labels(
    stratification = "Stratified by",
    subgroup = "Subgroup",
    category = "Indoor ALAN",
    Obesity_model_N = "N",
    Obesity_estimate = "OR (95% CI)",
    Diabetes_model_N = "N",
    Diabetes_estimate = "OR (95% CI)"
  ) %>%
  add_header_row(values = c("", "Obesity", "Diabetes"),
                 colwidths = c(3, 2, 2)) %>%
  merge_v(j = c("stratification", "subgroup")) %>%
  # base style (replaces theme_booktabs)
  border_remove() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 7.5, part = "all") %>%
  # header: grey fill, bold, centred, thin rules
  bg(bg = "#D9D9D9", part = "header") %>%
  bold(part = "header") %>%
  align(align = "center", part = "header") %>%
  align(j = 1:3, align = "left", part = "header") %>%
  hline_top(border = thin, part = "header") %>%
  hline_bottom(border = thin, part = "header") %>%
  # body
  align(j = 1:3, align = "left", part = "body") %>%
  align(j = 4:7, align = "center", part = "body") %>%
  valign(valign = "top", part = "body") %>%
  # light grey shading on the stratifier label column
  bg(j = "stratification", bg = "#EEEEEE", part = "body") %>%
  bold(j = "stratification", part = "body") %>%
  # thin rule between stratifier blocks, and at the bottom
  hline(i = which(table3_display$stratification !=
                    dplyr::lead(table3_display$stratification, default = "")),
        border = thin, part = "body") %>%
  hline_bottom(border = thin, part = "body") %>%
  padding(padding = 3, part = "all") %>%
  add_footer_lines(values = c(
    paste("Model 3: age, sex, centre, education, smoking, WCRF score",
          "(without the BMI/body-fatness component), continuous UVI and SHSS."),
    paste("Sex is omitted in sex-stratified models;",
          "centre is omitted in city-stratified models.",
          "Other constant covariates, if any, are omitted with a warning."),
    paste("Sex, chronotype and city are analysed as separate",
          "stratifications, not jointly."),
    paste("Samples are outcome-specific and match Table 2 Model 3.",
          "Missing smoking is retained as a separate category; other required",
          "missing values (including WCRF and sleep score) are excluded."),
    paste("Participants missing chronotype are excluded only from",
          "chronotype-stratified analyses.",
          "City strata are restricted to Barcelona or Madrid."),
    paste("N = total participants in each subgroup model",
          "(repeated across ALAN categories);",
          "OR = odds ratio; CI = Wald 95% confidence interval;",
          "ref = reference (total darkness)."),
    interaction_note
  )) %>%
  font(fontname = "Arial", part = "footer") %>%
  fontsize(size = 7, part = "footer") %>%
  align(align = "left", part = "footer") %>%
  autofit() %>%
  set_table_properties(layout = "autofit", width = 1)

# ------------------------------------------------------------
# Export editable Word document
# ------------------------------------------------------------

landscape_section <- officer::prop_section(
  page_size = officer::page_size(orient = "landscape",
                                 width = 8.27, height = 11.69),
  page_margins = officer::page_mar(top = 0.5, bottom = 0.5,
                                   left = 0.5, right = 0.5)
)

word_doc <- officer::read_docx()
word_doc <- officer::body_set_default_section(word_doc, landscape_section)

word_doc <- officer::body_add_par(
  word_doc,
  paste("Table 4. Associations of indoor ALAN with obesity and",
        "diabetes, stratified by sex, chronotype and city (Model 3)."),
  style = "Normal")
word_doc <- flextable::body_add_flextable(word_doc, value = table3_indoor)

print(word_doc, target = "output/Table4_stratified_indoor_ALAN.docx")

