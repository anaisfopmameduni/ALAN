# ============================================================
# Table 5: Outdoor ALAN (MSI-GR, longest residence), Model 3
# stratified by sex, chronotype and city
#
# Outcomes: obesity and diabetes, analysed separately
#
# Exposure: ms_gr_longest (continuous) cut into tertiles over the
# full outdoor sample, as in Table 2 (lowest tertile = reference).
#
# Model 3 (as in Table 2):
# age, sex, centre, education, smoking, WCRF score (no BMI component),
# continuous UVI and SHSS.
#
# Sex is omitted within sex strata.
# Centre is omitted within city strata.
# Chronotype is used for stratification, not added as a covariate.
#
# P interaction (LRT of exposure x stratifier) is computed and saved
# to CSV, but not shown in the table; it is summarised in a note.
#
# Outputs:
#   output/Table5_stratified_outdoor_ALAN.docx
#   output/table5_outdoor_numeric_results.csv
#   output/table5_outdoor_interaction_tests.csv
# The forest plot is produced by forest_table5_outdoor_alan.R
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")

dir.create("output", recursive = TRUE, showWarnings = FALSE)

# ---------------- settings ----------------
n_groups_outdoor <- 3
exposure_labels  <- c("Lowest tertile", "Middle tertile", "Highest tertile")
stopifnot(length(exposure_labels) == n_groups_outdoor)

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

# Tie-safe groups: values equal to a cut-point go to the lower group
make_groups <- function(x, n) {
  q <- quantile(x, probs = seq(0, 1, length.out = n + 1)[2:n],
                na.rm = TRUE, type = 7)
  brks <- c(-Inf, q, Inf)
  if (anyDuplicated(brks))
    stop("Cut-points are tied; fewer than ", n, " groups possible.")
  out <- rep(NA_integer_, length(x))
  ok <- !is.na(x)
  out[ok] <- cut(x[ok], breaks = brks, labels = FALSE, right = TRUE)
  list(group = out, cuts = unname(q))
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
         "Observed area values: ", paste(sort(unique(x)), collapse = ", "),
         ". Update identify_city() using your actual area labels.")
  if (anyNA(city))
    stop("Some outdoor participants have missing or unrecognised city ",
         "labels. Check area before proceeding.")
  factor(city, levels = c("Barcelona", "Madrid"))
}

# ------------------------------------------------------------
# Validate and prepare variables
# ------------------------------------------------------------

required <- unique(c("participant_id", names(outcomes), model3_covariates,
                     "chronotype_3", "area", "ms_gr_longest"))

missing_vars <- setdiff(required, names(outdoor_dat))
if (length(missing_vars) > 0)
  stop("Required variables not found: ", paste(missing_vars, collapse = ", "))

if (anyNA(outdoor_dat$participant_id) ||
    anyDuplicated(outdoor_dat$participant_id) > 0)
  stop("participant_id must be non-missing and unique.")

outdoor_dat$city <- identify_city(outdoor_dat$area)

numeric_vars <- setdiff(required, c("participant_id", "area"))
for (variable in numeric_vars)
  outdoor_dat[[variable]] <- numeric_codes(outdoor_dat[[variable]], variable)

# Tertiles over the full outdoor sample (as in Table 2)
grp <- make_groups(outdoor_dat$ms_gr_longest, n_groups_outdoor)
outdoor_dat$exposure_code <- grp$group
cut_text <- paste(formatC(grp$cuts, digits = 3, format = "g"), collapse = ", ")
cat("\n==== ms_gr_longest groups ====\n")
print(table(outdoor_dat$exposure_code, useNA = "ifany"))
print(tapply(outdoor_dat$ms_gr_longest, outdoor_dat$exposure_code, range))

check_codes(outdoor_dat$obesity_status, c(0, 1), "obesity_status")
check_codes(outdoor_dat$diabetes_binary, c(0, 1), "diabetes_binary")
check_codes(outdoor_dat$sex, c(1, 2), "sex")
check_codes(outdoor_dat$education, 1:4, "education")
check_codes(outdoor_dat$chronotype_3, 1:3, "chronotype_3")
check_codes(outdoor_dat$exposure_code, seq_along(exposure_labels), "exposure_code")

outdoor_model_dat <- outdoor_dat %>%
  mutate(
    exposure = factor(exposure_code, levels = seq_along(exposure_labels),
                      labels = exposure_labels),
    sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
    centre = factor(centre),
    education = factor(education, levels = 1:4,
                       labels = c("Less than primary school", "Primary school",
                                  "Secondary school", "University")),
    smoking_status = missing_category(smoking_status),
    chronotype = factor(chronotype_3, levels = 1:3,
                        labels = c("Morning", "Intermediate", "Evening"))
  )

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
  
  model_formula <- reformulate(c("exposure", varying), response = outcome)
  
  fv <- c("exposure", varying)
  fv <- fv[vapply(dat[fv], is.factor, logical(1))]
  contr <- setNames(rep(list("contr.treatment"), length(fv)), fv)
  
  model <- glm(model_formula, data = dat, family = binomial(link = "logit"),
               contrasts = contr, na.action = na.fail)
  
  if (!model$converged) stop("Model did not converge: ", context)
  if (anyNA(coef(model)))
    stop("Aliased coefficients in ", context,
         ". Inspect this subgroup before reporting.")
  if (any(fitted(model) < 1e-8 | fitted(model) > 1 - 1e-8))
    warning(context, ": extreme fitted probabilities. ",
            "Inspect for separation or sparse data before reporting.")
  model
}

# ------------------------------------------------------------
# Extract ORs and Wald 95% confidence intervals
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

table5_analyses <- list()

for (outcome in names(outcomes)) {
  required_model <- c(outcome, "exposure", model3_covariates)
  
  parent_sample <- outdoor_model_dat[
    complete.cases(outdoor_model_dat[, required_model, drop = FALSE]), ,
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
      
      context <- paste("Outdoor ALAN", outcomes[[outcome]],
                       stratification, subgroup, sep = " / ")
      
      model <- fit_subgroup(subgroup_dat, outcome, covariates, context)
      
      results <- extract_results(model, subgroup_dat, outcome) %>%
        mutate(
          section = "Outdoor ALAN",
          outcome = .env$outcomes[[.env$outcome]],
          stratification = .env$stratification,
          subgroup = .env$subgroup,
          model_N = nobs(.env$model),
          .before = 1
        )
      
      key <- paste(outcome, stratification, subgroup, sep = "_")
      
      table5_analyses[[key]] <- list(
        model = model,
        participant_ids = subgroup_dat$participant_id,
        results = results,
        sample_sizes = data.frame(
          section = "Outdoor ALAN",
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

table5_numeric_results <- bind_rows(lapply(table5_analyses, function(x) x$results))
table5_sample_sizes    <- bind_rows(lapply(table5_analyses, function(x) x$sample_sizes))

print(table5_sample_sizes, row.names = FALSE)

write.csv(table5_numeric_results, "output/table5_outdoor_numeric_results.csv",
          row.names = FALSE)

# ------------------------------------------------------------
# Interaction tests: exposure x stratifier (likelihood-ratio test)
# Computed for the note; not shown as table columns.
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
  parent <- outdoor_model_dat[complete.cases(
    outdoor_model_dat[, c(outcome, "exposure", model3_covariates)]), ]
  bind_rows(lapply(names(stratifications), function(s) {
    cbind(outcome = outcomes[[outcome]], stratification = s,
          test_interaction(parent, outcome, stratifications[[s]]))
  }))
})) %>%
  mutate(p_fmt = ifelse(p_LRT < 0.001, "<0.001", sprintf("%.3f", p_LRT)))

print(interaction_tests)

write.csv(interaction_tests, "output/table5_outdoor_interaction_tests.csv",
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

display_results <- table5_numeric_results %>%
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

table5_display <- display_order %>%
  left_join(display_results, by = c("stratification", "subgroup", "category")) %>%
  select(stratification, subgroup, category,
         Obesity_model_N, Obesity_estimate,
         Diabetes_model_N, Diabetes_estimate)

thin <- fp_border(color = "black", width = 0.75)

table5_outdoor <- flextable(table5_display) %>%
  set_header_labels(
    stratification = "Stratified by",
    subgroup = "Subgroup",
    category = "Outdoor ALAN (MSI-GR)",
    Obesity_model_N = "N",
    Obesity_estimate = "OR (95% CI)",
    Diabetes_model_N = "N",
    Diabetes_estimate = "OR (95% CI)"
  ) %>%
  add_header_row(values = c("", "Obesity", "Diabetes"),
                 colwidths = c(3, 2, 2)) %>%
  merge_v(j = c("stratification", "subgroup")) %>%
  border_remove() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 7.5, part = "all") %>%
  bg(bg = "#D9D9D9", part = "header") %>%
  bold(part = "header") %>%
  align(align = "center", part = "header") %>%
  align(j = 1:3, align = "left", part = "header") %>%
  hline_top(border = thin, part = "header") %>%
  hline_bottom(border = thin, part = "header") %>%
  align(j = 1:3, align = "left", part = "body") %>%
  align(j = 4:7, align = "center", part = "body") %>%
  valign(valign = "top", part = "body") %>%
  bg(j = "stratification", bg = "#EEEEEE", part = "body") %>%
  bold(j = "stratification", part = "body") %>%
  hline(i = which(table5_display$stratification !=
                    dplyr::lead(table5_display$stratification, default = "")),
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
    paste0("Outdoor ALAN is MSI-GR at the longest residence, categorised into ",
           n_groups_outdoor, " groups of the continuous measure over the full ",
           "outdoor sample (lowest group = reference). Cut-points: ",
           cut_text, "."),
    paste("Samples are outcome-specific and match Table 2 Model 3.",
          "Missing smoking is retained as a separate category; other required",
          "missing values (including WCRF and sleep score) are excluded."),
    paste("Participants missing chronotype are excluded only from",
          "chronotype-stratified analyses.",
          "City strata are restricted to Barcelona or Madrid."),
    paste0("N = total participants in each subgroup model (repeated across ",
           "ALAN categories); OR = odds ratio; CI = Wald 95% confidence ",
           "interval; ref = reference (", tolower(exposure_labels[1]), ")."),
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
  paste("Table 5. Associations of outdoor ALAN (MSI-GR) with obesity and",
        "diabetes, stratified by sex, chronotype and city (Model 3)."),
  style = "Normal")
word_doc <- flextable::body_add_flextable(word_doc, value = table5_outdoor)

print(word_doc, target = "output/Table5_stratified_outdoor_ALAN.docx")

table5_outdoor