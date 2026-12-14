# ============================================================
# Table 2A/2B: indoor ALAN and outdoor ALAN (four exposures)
# vs obesity (2A) and diabetes (2B)
#
# Models:
#  Model 1: ALAN + age, sex, centre, education
#  Model 2: Model 1 + smoking, WCRF score (no BMI component), UVI
#  Model 3: Model 2 + SHSS
# P for trend: ordered category number as one numeric term.
# Output: output/Table2_ALAN_obesity_and_diabetes.docx
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

indoor_dat  <- readRDS("data/cleaned_analysis_data_indoor.rds")
outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

# ---------------- settings ----------------
n_groups_outdoor <- 3   # 5 = quintiles, 3 = tertiles

indoor_labels <- c("Total darkness", "Almost dark", "Tenuous", "Bright")

outdoor_labels <- switch(
  as.character(n_groups_outdoor),
  "5" = c("Very low level", "Low level", "Intermediate level",
          "High level", "Very high level"),
  "3" = c("Lowest tertile", "Middle tertile", "Highest tertile"),
  paste0("Group ", seq_len(n_groups_outdoor))
)

outdoor_exposures <- c(
  ms_gr_longest          = "MSI-GR",
  impaired_ms_gr_longest = "MSI impact-GR",
  vlggr_longest          = "Visual light-GR",
  impvlggr_longest       = "Visual light impact-GR"
)
stopifnot(all(names(outdoor_exposures) %in% names(outdoor_dat)))
stopifnot("indoor_alan" %in% names(indoor_dat))

demographic_covariates <- c("age_years", "sex", "centre", "education")
lifestyle_covariates <- c(demographic_covariates, "smoking_status",
                          "score_WCRF_dietary_nobmi", "uvi")
model3_covariates <- c(lifestyle_covariates, "simplified_healthy_sleep_score")

main_model_sets <- list(
  Model1 = demographic_covariates,
  Model2 = lifestyle_covariates,
  Model3 = model3_covariates
)

outcomes <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")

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

# Prepare one exposure block
prepare_block <- function(dat, exposure_variable, kind, labels) {
  cuts <- NULL
  x <- numeric_codes(dat[[exposure_variable]], exposure_variable)
  if (kind == "outdoor") {
    g <- make_groups(x, length(labels))
    dat$exposure_code <- g$group
    cuts <- g$cuts
    cat("\n====", exposure_variable, "====\n")
    print(table(dat$exposure_code, useNA = "ifany"))
    print(tapply(x, dat$exposure_code, range))
  } else {
    dat$exposure_code <- x
  }
  
  required <- unique(c("participant_id", "obesity_status", "diabetes_binary",
                       model3_covariates, "exposure_code"))
  missing_vars <- setdiff(required, names(dat))
  if (length(missing_vars) > 0)
    stop("Required variables not found: ", paste(missing_vars, collapse = ", "))
  if (anyNA(dat$participant_id) || anyDuplicated(dat$participant_id) > 0)
    stop("participant_id must be non-missing and unique.")
  
  for (v in setdiff(required, "participant_id"))
    dat[[v]] <- numeric_codes(dat[[v]], v)
  
  check_codes(dat$obesity_status, c(0, 1), "obesity_status")
  check_codes(dat$diabetes_binary, c(0, 1), "diabetes_binary")
  check_codes(dat$sex, c(1, 2), "sex")
  check_codes(dat$education, 1:4, "education")
  check_codes(dat$exposure_code, seq_along(labels), exposure_variable)
  
  dat <- dat %>%
    mutate(
      exposure = factor(exposure_code, levels = seq_along(labels),
                        labels = labels),
      sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
      centre = factor(centre),
      education = factor(education, levels = 1:4,
                         labels = c("Less than primary school",
                                    "Primary school",
                                    "Secondary school", "University")),
      smoking_status = missing_category(smoking_status)
    )
  list(dat = dat, cuts = cuts)
}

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
                               function(x) length(unique(x)) > 1, logical(1))]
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
  if (anyNA(coef(m))) warning("Aliased coefficients detected: ", deparse(f))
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
  
  data.frame(category = exposure_labels) %>% left_join(res, by = "category")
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
              noncases = sum(.data[[outcome]] == 0), .groups = "drop") %>%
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

trend_p <- function(dat, outcome, covariates) {
  s <- make_analysis_sample(dat, outcome, model3_covariates)
  s$exposure_num <- as.numeric(s$exposure)
  vary <- covariates[vapply(s[covariates],
                            function(x) length(unique(x)) > 1, logical(1))]
  m <- glm(reformulate(c("exposure_num", vary), response = outcome),
           data = s, family = binomial())
  summary(m)$coefficients["exposure_num", "Pr(>|z|)"]
}

run_analysis <- function(dat, outcome, outcome_label, exposure_labels,
                         group, section) {
  main_sample <- make_analysis_sample(dat, outcome, model3_covariates)
  models <- lapply(main_model_sets, function(cv)
    fit_model(main_sample, outcome, cv, exposure_labels[1]))
  main_counts <- count_outcomes(main_sample, outcome, exposure_labels)
  
  results <- bind_rows(lapply(names(models), function(mn) {
    extract_results(models[[mn]], exposure_labels) %>%
      mutate(group = group, section = section, outcome = outcome_label,
             model = mn, model_N = nobs(models[[mn]]), .before = 1)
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
    mutate(type = "data")
  
  trend_row <- display[1, , drop = FALSE]
  trend_row[1, ] <- ""
  trend_row$category <- "P for trend"
  trend_row$type <- "data"
  for (mn in names(main_model_sets))
    trend_row[[mn]] <- fmt_p(trend_p(dat, outcome, main_model_sets[[mn]]))
  display <- bind_rows(display, trend_row) %>%
    mutate(group = group, section = section, .before = 1)
  
  model_counts <- bind_rows(lapply(names(models), function(mn) {
    y <- model.response(model.frame(models[[mn]]))
    data.frame(group = group, section = section, outcome = outcome_label,
               model = mn, N = length(y), cases = sum(y == 1),
               noncases = sum(y == 0))
  }))
  
  list(results = results, model_counts = model_counts, display = display)
}

# ---------------- prepare blocks ----------------
indoor_prep <- prepare_block(indoor_dat, "indoor_alan", "indoor", indoor_labels)

outdoor_preps <- lapply(names(outdoor_exposures), function(v)
  prepare_block(outdoor_dat, v, "outdoor", outdoor_labels))
names(outdoor_preps) <- names(outdoor_exposures)

blocks <- c(
  list(list(dat = indoor_prep$dat, labels = indoor_labels,
            group = "Indoor ALAN", section = "Indoor ALAN")),
  lapply(names(outdoor_exposures), function(v)
    list(dat = outdoor_preps[[v]]$dat, labels = outdoor_labels,
         group = "Outdoor ALAN", section = outdoor_exposures[[v]]))
)

analyses <- list()
for (b in blocks) {
  for (o in names(outcomes)) {
    analyses[[paste(b$section, o)]] <- c(
      list(outcome = outcomes[[o]]),
      run_analysis(b$dat, o, outcomes[[o]], b$labels, b$group, b$section)
    )
  }
}

numeric_results <- bind_rows(lapply(analyses, `[[`, "results"))
model_sample_sizes <- bind_rows(lapply(analyses, `[[`, "model_counts"))
print(as.data.frame(model_sample_sizes), row.names = FALSE)

write.csv(numeric_results, "output/table2_numeric_results.csv", row.names = FALSE)
write.csv(model_sample_sizes, "output/table2_model_sample_sizes.csv",
          row.names = FALSE)

# ---------------- Word tables ----------------
cut_text <- paste(vapply(names(outdoor_exposures), function(v) {
  paste0(outdoor_exposures[[v]], ": ",
         paste(formatC(outdoor_preps[[v]]$cuts, digits = 3, format = "g"),
               collapse = ", "))
}, character(1)), collapse = "; ")

make_display_data <- function(outcome_label) {
  sel <- Filter(function(a) identical(a$outcome, outcome_label), analyses)
  bind_rows(lapply(sel, `[[`, "display"))
}

make_word_table <- function(dat) {
  empty <- function(label, type) {
    data.frame(category = label, main_cases = "", main_noncases = "",
               Model1 = "", Model2 = "", Model3 = "", type = type)
  }
  
  rows <- list()
  for (g in unique(dat$group)) {
    rows[[length(rows) + 1]] <- empty(g, "group")
    dg <- dat %>% filter(group == g)
    for (s in unique(dg$section)) {
      if (g == "Outdoor ALAN")
        rows[[length(rows) + 1]] <- empty(s, "sub")
      rows[[length(rows) + 1]] <- dg %>% filter(section == s) %>%
        select(category, main_cases, main_noncases, Model1, Model2, Model3, type)
    }
  }
  body <- bind_rows(rows)
  group_rows <- which(body$type == "group")
  sub_rows   <- which(body$type == "sub")
  trend_rows <- which(body$category == "P for trend")
  body <- body %>% select(-type)
  
  notes <- c(
    "Model 1: ALAN + age, sex, centre and education.",
    paste("Model 2: Model 1 + smoking, WCRF score without the",
          "BMI/body-fatness component, and continuous UVI."),
    "Model 3: Model 2 + SHSS.",
    paste0("Outdoor ALAN is the exposure at the longest residence, categorised ",
           "into ", n_groups_outdoor, " groups of the continuous measure ",
           "(lowest group = reference). Cut-points: ", cut_text, "."),
    paste("Counts describe Models 1 through 3, which use identical",
          "participants within each ALAN exposure; the sample can differ",
          "between exposures."),
    paste("Percentages are within each ALAN category and analysis sample.",
          "Cases and non-cases sum to 100% apart from rounding."),
    paste("Missing smoking is retained as a separate category. Other required",
          "missing values (including WCRF and sleep score) are excluded."),
    paste("P for trend: the ordered category number was entered as one",
          "numeric term (categories assumed equally spaced)."),
    paste("Results for outdoor exposures other than MSI-GR are exploratory."),
    "OR = odds ratio; CI = Wald 95% confidence interval; ref = reference."
  )
  
  flextable(body) %>%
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
    bold(i = group_rows, part = "body") %>%
    bg(i = group_rows, bg = "#D9D9D9", part = "body") %>%
    bold(i = sub_rows, part = "body") %>%
    italic(i = sub_rows, part = "body") %>%
    bg(i = sub_rows, bg = "#EEEEEE", part = "body") %>%
    italic(i = trend_rows, part = "body") %>%
    align(j = 2:ncol(body), align = "center", part = "all") %>%
    align(j = "category", align = "left", part = "all") %>%
    valign(valign = "center", part = "all") %>%
    padding(padding = 3, part = "all") %>%
    add_footer_lines(values = notes) %>%
    fontsize(size = 7, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
}

table2_obesity  <- make_word_table(make_display_data("Obesity"))
table2_diabetes <- make_word_table(make_display_data("Diabetes"))

landscape_section <- officer::prop_section(
  page_size = officer::page_size(orient = "landscape",
                                 width = 8.27, height = 11.69),
  page_margins = officer::page_mar(top = 0.5, bottom = 0.5,
                                   left = 0.4, right = 0.4)
)

word_doc <- officer::read_docx()
word_doc <- officer::body_set_default_section(word_doc, landscape_section)
word_doc <- officer::body_add_par(
  word_doc,
  paste("Table 2A. Associations of indoor and outdoor ALAN",
        "with obesity"), style = "Normal")
word_doc <- flextable::body_add_flextable(word_doc, value = table2_obesity)
word_doc <- officer::body_add_break(word_doc)
word_doc <- officer::body_add_par(
  word_doc,
  paste("Table 2B. Associations of indoor and outdoor ALAN",
        "with diabetes"), style = "Normal")
word_doc <- flextable::body_add_flextable(word_doc, value = table2_diabetes)

print(word_doc, target = "output/Table2_ALAN_obesity_and_diabetes.docx")

table2_obesity
table2_diabetes