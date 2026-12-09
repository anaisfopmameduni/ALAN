# ============================================================
# Table 2 ALTERNATIVE: outdoor ALAN in TERTILES
# (indoor ALAN unchanged)
#
# Outdoor exposure: tertiles of continuous ms_gr_longest
# (GR-channel MSI, longest residence), T1 = reference.
# Models 1-3 as in table2_overall_alan.R, plus P for trend.
# Output: output/Table2_ALAN_outdoor_tertiles.docx
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

indoor_dat  <- readRDS("data/cleaned_analysis_data_indoor.rds")
outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

indoor_labels  <- c("Total darkness", "Almost dark", "Tenuous", "Bright")
outdoor_labels <- c("Lowest tertile", "Middle tertile", "Highest tertile")

demographic_covariates <- c(
  "age_years", "sex", "centre", "education"
)

lifestyle_covariates <- c(
  demographic_covariates,
  "smoking_status",
  "score_WCRF_dietary_nobmi",
  "uvi"
)

sleep_covariates <- c(
  "simplified_healthy_sleep_score"
)

model3_covariates <- c(
  lifestyle_covariates,
  sleep_covariates
)

main_model_sets <- list(
  Model1 = demographic_covariates,
  Model2 = lifestyle_covariates,
  Model3 = model3_covariates
)

# ---------------- helpers ----------------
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
  observed <- sort(setdiff(unique(x), "Missing"))
  factor(x, levels = c(observed, "Missing"))
}

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# ---------------- outdoor tertiles ----------------
# Tertiles are cut from the continuous MSI (not from the quintile
# variable and not from ms_bg). Participants with missing MSI stay NA.
outdoor_dat$ms_gr_longest_num <- numeric_codes(
  outdoor_dat$ms_gr_longest, "ms_gr_longest")

ok <- !is.na(outdoor_dat$ms_gr_longest_num)
outdoor_dat$ms_gr_longest_tertile <- NA_integer_
outdoor_dat$ms_gr_longest_tertile[ok] <-
  dplyr::ntile(outdoor_dat$ms_gr_longest_num[ok], 3)

print(table(outdoor_dat$ms_gr_longest_tertile, useNA = "ifany"))
print(tapply(outdoor_dat$ms_gr_longest_num,
             outdoor_dat$ms_gr_longest_tertile, range))

# ---------------- data preparation ----------------
prepare_table2_data <- function(dat, exposure_variable, exposure_labels) {
  required <- unique(c("participant_id", "obesity_status", "diabetes_binary",
                       model3_covariates, exposure_variable))
  missing_vars <- setdiff(required, names(dat))
  if (length(missing_vars) > 0)
    stop("Required variables not found: ",
         paste(missing_vars, collapse = ", "))
  if (anyNA(dat$participant_id) || anyDuplicated(dat$participant_id) > 0)
    stop("participant_id must be non-missing and unique.")
  
  for (variable in setdiff(
    required,
    c("participant_id", "score_WCRF_dietary_nobmi", sleep_covariates)
  )) {
    dat[[variable]] <- numeric_codes(dat[[variable]], variable)
  }
  
  dat$score_WCRF_dietary_nobmi <- numeric_codes(
    dat$score_WCRF_dietary_nobmi,
    "score_WCRF_dietary_nobmi"
  )
  
  dat$SHSS <- numeric_codes(dat$simplified_healthy_sleep_score, "simplified_healthy_sleep_score")
  
  check_codes(dat$obesity_status, c(0, 1), "obesity_status")
  check_codes(dat$diabetes_binary, c(0, 1), "diabetes_binary")
  check_codes(dat$sex, c(1, 2), "sex")
  check_codes(dat$education, 1:4, "education")
  check_codes(dat[[exposure_variable]], seq_along(exposure_labels),
              exposure_variable)
  
  dat %>%
    mutate(
      exposure = factor(.data[[exposure_variable]],
                        levels = seq_along(exposure_labels),
                        labels = exposure_labels),
      sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
      centre = factor(centre),
      education = factor(education, levels = 1:4,
                         labels = c("Less than primary school",
                                    "Primary school",
                                    "Secondary school", "University")),
      socioeconomic_score = missing_category(socioeconomic_score),
      smoking_status      = missing_category(smoking_status)
    )
}

indoor_model_dat <- prepare_table2_data(
  indoor_dat, "indoor_alan", indoor_labels)

outdoor_model_dat <- prepare_table2_data(
  outdoor_dat, "ms_gr_longest_tertile", outdoor_labels)

make_analysis_sample <- function(dat, outcome, covariates) {
  required <- unique(c(outcome, "exposure", covariates))
  dat[complete.cases(dat[, required, drop = FALSE]), , drop = FALSE] %>%
    droplevels()
}

# ---------------- models ----------------
fit_model <- function(dat, outcome, covariates, reference) {
  if (nrow(dat) == 0) stop("The analysis sample is empty.")
  if (!setequal(unique(dat[[outcome]]), c(0, 1)))
    stop(outcome, " must contain both cases (1) and non-cases (0).")
  if (nlevels(dat$exposure) < 2 || levels(dat$exposure)[1] != reference)
    stop("Reference category absent, or fewer than two categories.")
  
  varying <- covariates[vapply(dat[covariates],
                               function(x) length(unique(x)) > 1,
                               logical(1))]
  omitted <- setdiff(covariates, varying)
  if (length(omitted) > 0)
    warning("Constant covariates omitted: ", paste(omitted, collapse = ", "))
  
  f <- reformulate(c("exposure", varying), response = outcome)
  
  fv <- c("exposure", varying)
  fv <- fv[vapply(dat[fv], is.factor, logical(1))]
  contr <- setNames(rep(list("contr.treatment"), length(fv)), fv)
  
  m <- glm(f, data = dat, family = binomial(link = "logit"),
           contrasts = contr, na.action = na.fail)
  if (!m$converged) stop("Model did not converge: ", deparse(f))
  if (anyNA(coef(m)))
    warning("Aliased coefficients detected: ", deparse(f))
  m
}

extract_results <- function(model, exposure_labels) {
  beta <- coef(model)
  se <- sqrt(diag(vcov(model)))
  z <- qnorm(0.975)
  lv <- model$xlevels$exposure
  
  res <- data.frame(category = lv, OR = NA_real_, LCI = NA_real_,
                    UCI = NA_real_, p_value = NA_real_)
  res$OR[1] <- 1
  
  pos <- match(paste0("exposure", lv[-1]), names(beta))
  if (anyNA(pos)) stop("Could not match exposure coefficients.")
  b <- beta[pos]; s <- se[pos]
  
  res$OR[-1]  <- exp(b)
  res$LCI[-1] <- exp(b - z * s)
  res$UCI[-1] <- exp(b + z * s)
  res$p_value[-1] <- 2 * pnorm(-abs(b / s))
  
  data.frame(category = exposure_labels) %>%
    left_join(res, by = "category")
}

format_or_ci <- function(or, lci, uci, is_reference) {
  r <- rep("Not estimable", length(or))
  v <- is.finite(or) & is.finite(lci) & is.finite(uci)
  r[v] <- sprintf("%.2f (%.2f, %.2f)", or[v], lci[v], uci[v])
  r[is_reference] <- "1.00 (ref)"
  r
}

count_outcomes <- function(dat, outcome, exposure_labels) {
  counts <- dat %>%
    group_by(exposure, .drop = FALSE) %>%
    summarise(N = n(),
              cases = sum(.data[[outcome]] == 1),
              noncases = sum(.data[[outcome]] == 0),
              .groups = "drop") %>%
    mutate(category = as.character(exposure)) %>%
    select(-exposure)
  
  data.frame(category = exposure_labels) %>%
    left_join(counts, by = "category") %>%
    mutate(
      across(c(N, cases, noncases), ~ replace_na(.x, 0L)),
      cases_display = if_else(N > 0,
                              sprintf("%d (%.1f%%)", cases, 100 * cases / N), "0 (NA)"),
      noncases_display = if_else(N > 0,
                                 sprintf("%d (%.1f%%)", noncases, 100 * noncases / N), "0 (NA)")
    )
}

# P for trend: category number (1..k) as one numeric term, same
# shared sample as Models 1-3
trend_p <- function(dat, outcome, covariates) {
  s <- make_analysis_sample(dat, outcome, model3_covariates)
  s$exposure_num <- as.numeric(s$exposure)
  vary <- covariates[vapply(s[covariates],
                            function(x) length(unique(x)) > 1, logical(1))]
  m <- glm(reformulate(c("exposure_num", vary), response = outcome),
           data = s, family = binomial())
  summary(m)$coefficients["exposure_num", "Pr(>|z|)"]
}

run_analysis <- function(dat, outcome, outcome_label,
                         exposure_labels, section) {
  main_sample <- make_analysis_sample(dat, outcome, model3_covariates)
  
  models <- lapply(main_model_sets, function(cv)
    fit_model(main_sample, outcome, cv, exposure_labels[1]))
  
  main_counts <- count_outcomes(main_sample, outcome, exposure_labels)
  
  results <- bind_rows(lapply(names(models), function(mn) {
    extract_results(models[[mn]], exposure_labels) %>%
      mutate(section = section, outcome = outcome_label, model = mn,
             model_N = nobs(models[[mn]]), .before = 1)
  }))
  
  estimates_wide <- results %>%
    mutate(estimate = format_or_ci(OR, LCI, UCI,
                                   category == exposure_labels[1])) %>%
    select(category, model, estimate) %>%
    pivot_wider(names_from = model, values_from = estimate)
  
  display <- main_counts %>%
    select(category, main_cases = cases_display,
           main_noncases = noncases_display) %>%
    left_join(estimates_wide, by = "category") %>%
    mutate(section = section, .before = 1) %>%
    select(section, category, main_cases, main_noncases,
           Model1, Model2, Model3)
  
  trend_row <- display[1, , drop = FALSE]
  trend_row[1, ] <- ""
  trend_row$section  <- section
  trend_row$category <- "P for trend"
  for (mn in names(main_model_sets))
    trend_row[[mn]] <- fmt_p(trend_p(dat, outcome, main_model_sets[[mn]]))
  display <- bind_rows(display, trend_row)
  
  model_counts <- bind_rows(lapply(names(models), function(mn) {
    y <- model.response(model.frame(models[[mn]]))
    data.frame(section = section, outcome = outcome_label, model = mn,
               N = length(y), cases = sum(y == 1), noncases = sum(y == 0))
  }))
  
  list(outcome = outcome_label, section = section, models = models,
       results = results, model_counts = model_counts, display = display)
}

data_sets <- list(
  indoor  = list(dat = indoor_model_dat,  labels = indoor_labels,
                 section = "Indoor ALAN"),
  outdoor = list(dat = outdoor_model_dat, labels = outdoor_labels,
                 section = "Outdoor ALAN (tertiles)")
)

outcomes <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")

analyses <- list()
for (dn in names(data_sets)) {
  sp <- data_sets[[dn]]
  for (o in names(outcomes)) {
    analyses[[paste(dn, o, sep = "_")]] <- run_analysis(
      sp$dat, o, unname(outcomes[o]), sp$labels, sp$section)
  }
}

model_sample_sizes <- bind_rows(lapply(analyses, function(x) x$model_counts))
print(model_sample_sizes)

numeric_results <- bind_rows(lapply(analyses, function(x) x$results))
write.csv(numeric_results,
          "output/table2_tertiles_numeric_results.csv", row.names = FALSE)
write.csv(model_sample_sizes,
          "output/table2_tertiles_model_sample_sizes.csv", row.names = FALSE)

make_display_data <- function(analyses, outcome_label) {
  sel <- analyses[vapply(analyses,
                         function(x) identical(x$outcome, outcome_label),
                         logical(1))]
  bind_rows(lapply(sel, function(x) x$display))
}

obesity_display  <- make_display_data(analyses, "Obesity")
diabetes_display <- make_display_data(analyses, "Diabetes")

# ---------------- Word tables ----------------
make_word_table <- function(dat) {
  sections <- unique(dat$section)
  
  body <- bind_rows(lapply(sections, function(sn) {
    sd <- dat %>% filter(section == sn) %>% select(-section)
    heading <- sd[1, , drop = FALSE]
    heading[] <- ""
    heading$category <- sn
    bind_rows(heading, sd)
  }))
  
  section_rows <- which(body$category %in% sections)
  
  notes <- c(
    "Model 1: ALAN + age, sex, centre and education.",
    "Model 2: Model 1 + smoking, WCRF score without the",
          "BMI/body-fatness component, and continuous UVI.",
    "Model 3: Model 2 + SHSS.",
    paste("Outdoor ALAN is categorised into tertiles of continuous",
          "green-red MSI at the longest residence (lowest tertile = reference)."),
    paste("Counts describe Models 1 through 3, which use identical",
          "participants within each ALAN section."),
    paste("Percentages are within each ALAN category and analysis sample.",
          "Cases and non-cases sum to 100% apart from rounding."),
    paste("Missing smoking and sleep variables are retained as separate",
          "categories. Other required missing values are excluded."),
    paste("P for trend: the ordered category number was entered as one",
          "numeric term (categories assumed equally spaced)."),
    "OR = odds ratio; CI = Wald 95% confidence interval; ref = reference.",
    "Nutrition, additional pollutants and combined ALAN are not included."
  )
  
  ft <- flextable(body) %>%
    set_header_labels(category = "ALAN",
                      main_cases = "Cases, n (%)",
                      main_noncases = "Non-cases, n (%)",
                      Model1 = "Model 1", Model2 = "Model 2",
                      Model3 = "Model 3") %>%
    add_header_row(values = c("", "Main sample", "OR (95% CI)"),
                   colwidths = c(1, 2, 3)) %>%
    theme_booktabs() %>%
    font(fontname = "Arial", part = "all") %>%
    fontsize(size = 7.5, part = "all") %>%
    bold(part = "header") %>%
    bold(i = section_rows, part = "body") %>%
    bg(i = section_rows, bg = "#EEEEEE", part = "body") %>%
    align(j = 2:ncol(body), align = "center", part = "all") %>%
    align(j = "category", align = "left", part = "all") %>%
    valign(valign = "center", part = "all") %>%
    padding(padding = 3, part = "all") %>%
    add_footer_lines(values = notes) %>%
    fontsize(size = 7, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
  ft
}

table2a_tertiles <- make_word_table(obesity_display)
table2b_tertiles <- make_word_table(diabetes_display)

landscape_section <- officer::prop_section(
  page_size = officer::page_size(orient = "landscape",
                                 width = 8.27, height = 11.69),
  page_margins = officer::page_mar(top = 0.5, bottom = 0.5,
                                   left = 0.4, right = 0.4)
)

doc <- officer::read_docx()
doc <- officer::body_set_default_section(doc, landscape_section)
doc <- officer::body_add_par(
  doc, paste("Table 2A (alternative). Associations of indoor ALAN and",
             "outdoor ALAN tertiles with obesity"), style = "Normal")
doc <- flextable::body_add_flextable(doc, table2a_tertiles)
doc <- officer::body_add_break(doc)
doc <- officer::body_add_par(
  doc, paste("Table 2B (alternative). Associations of indoor ALAN and",
             "outdoor ALAN tertiles with diabetes"), style = "Normal")
doc <- flextable::body_add_flextable(doc, table2b_tertiles)

print(doc, target = "output/Table2_ALAN_outdoor_tertiles.docx")

table2a_tertiles
table2b_tertiles