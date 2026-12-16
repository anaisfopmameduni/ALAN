# ============================================================
# Table 6: sleep measures (SHSS, components, other domains)
# vs obesity and diabetes; overall + stratified by sex/chronotype
# Model 1: exposure + age, sex, centre, education
# Model 2: Model 1 + smoking, WCRF score (no BMI component), UVI
# (SHSS adjustment omitted: SHSS/its components are the exposure)
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

indoor_dat <- readRDS("data/cleaned_analysis_data_indoor.rds")
dir.create("output", recursive = TRUE, showWarnings = FALSE)

# candidate sleep variables available in the cleaned data (use to fill specs)
print(grep("sleep|siesta|chrono|sjl|bedtime|shss|latency|nap",
           names(indoor_dat), ignore.case = TRUE, value = TRUE))

demographic <- c("age_years", "sex", "centre", "education")
lifestyle   <- c(demographic, "smoking_status",
                 "score_WCRF_dietary_nobmi", "uvi")
outcomes <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")

# ---------------- exposures: EDIT HERE ----------------
cat_spec <- function(section, label, var, levels = NULL, labels = NULL,
                     skip = NULL)
  list(section = section, label = label, var = var, type = "cat",
       levels = levels, labels = labels, skip = skip)

cont_spec <- function(section, label, var, per_sd = FALSE,
                      unit_label = NULL, skip = NULL)
  list(section = section, label = label, var = var, type = "cont",
       per_sd = per_sd, skip = skip,
       unit_label = if (!is.null(unit_label)) unit_label
       else if (per_sd) "Per 1-SD increase" else "Per 1-unit increase")

specs <- list(
  cat_spec("Sleep score", "SHSS (grouped)",
           "simplified_healthy_sleep_group", levels = 0:2,
           labels = c("Optimal sleep", "Slightly unhealthy sleep",
                      "Unhealthy sleep")),
  cont_spec("Sleep score", "SHSS (continuous; higher = less healthy)",
            "simplified_healthy_sleep_score",
            unit_label = "Per 1-point increase"),
  
  # SHSS components and other sleep domains: replace var/levels/labels
  # with the names and codes in your cleaned dataset. Examples:
  cat_spec("Sleep domains", "Chronotype", "chronotype_3", levels = 1:3,
           labels = c("Morning", "Intermediate", "Evening"),
           skip = "chronotype")
  # cat_spec("SHSS components", "Sleep duration", "sleep_cat_3",
  #          levels = c(2, 1, 3), labels = c("7-8 h", "<7 h", ">8 h")),
  # cat_spec("SHSS components", "Sleep problems", "sleep_problems",
  #          levels = c(0, 1), labels = c("No", "Yes")),
  # cat_spec("Sleep domains", "Napping", "siesta_general",
  #          levels = c(0, 1), labels = c("No", "Yes")),
  # cont_spec("Sleep domains", "Social jet lag", "sjl_abs", per_sd = TRUE)
)

have <- vapply(specs, function(s) s$var %in% names(indoor_dat), logical(1))
if (any(!have)) message("Skipping (not in data): ",
                        paste(vapply(specs[!have], `[[`, "", "var"),
                              collapse = ", "))
specs <- specs[have]
for (i in seq_along(specs)) specs[[i]]$id <- i

# ---------------- helpers ----------------
numeric_codes <- function(x, variable) {
  if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
  if (is.factor(x)) x <- as.character(x)
  original <- x
  result <- suppressWarnings(as.numeric(x))
  if (any(!is.na(original) & is.na(result)))
    stop(variable, " contains non-numeric labels.")
  result
}

check_codes <- function(x, allowed, variable) {
  bad <- setdiff(unique(x[!is.na(x)]), allowed)
  if (length(bad) > 0)
    stop("Unexpected codes in ", variable, ": ", paste(bad, collapse = ", "))
}

missing_category <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "9"] <- "Missing"
  observed <- sort(setdiff(unique(x), "Missing"))
  factor(x, levels = c(observed, "Missing"))
}

fmt_p <- function(p) ifelse(is.na(p), "-",
                            ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

fmt_est <- function(or, lci, uci, ref) {
  r <- rep("Not estimable", length(or))
  ok <- is.finite(or) & is.finite(lci) & is.finite(uci)
  r[ok] <- sprintf("%.2f (%.2f, %.2f)", or[ok], lci[ok], uci[ok])
  r[ref] <- "1.00 (ref)"
  r
}

# ---------------- data preparation ----------------
dat <- indoor_dat
base_vars <- unique(c("participant_id", names(outcomes), lifestyle,
                      "chronotype_3"))
stopifnot(all(base_vars %in% names(dat)))
if (anyNA(dat$participant_id) || anyDuplicated(dat$participant_id) > 0)
  stop("participant_id must be non-missing and unique.")

for (v in setdiff(base_vars, "participant_id"))
  dat[[v]] <- numeric_codes(dat[[v]], v)

check_codes(dat$obesity_status, c(0, 1), "obesity_status")
check_codes(dat$diabetes_binary, c(0, 1), "diabetes_binary")
check_codes(dat$sex, c(1, 2), "sex")
check_codes(dat$education, 1:4, "education")
check_codes(dat$chronotype_3, 1:3, "chronotype_3")

dat <- dat %>%
  mutate(
    sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
    centre = factor(centre),
    education = factor(education, levels = 1:4,
                       labels = c("Less than primary school", "Primary school",
                                  "Secondary school", "University")),
    smoking_status = missing_category(smoking_status),
    chronotype_f = factor(chronotype_3, levels = 1:3,
                          labels = c("Morning", "Intermediate", "Evening"))
  )

strat_defs <- list(
  sex = list(var = "sex", levels = c("Male", "Female"),
             shown = c("Men", "Women"), omit = "sex"),
  chronotype = list(var = "chronotype_f",
                    levels = c("Morning", "Intermediate", "Evening"),
                    shown = c("Morning", "Intermediate", "Evening"),
                    omit = character(0))
)

# ---------------- models ----------------
fit_glm <- function(d, outcome, covariates, ref = NULL) {
  if (nrow(d) == 0) stop("empty sample")
  if (!setequal(unique(d[[outcome]]), c(0, 1))) stop("one outcome class only")
  if (is.factor(d$exposure) &&
      (nlevels(d$exposure) < 2 || (!is.null(ref) && levels(d$exposure)[1] != ref)))
    stop("reference category absent or fewer than two categories")
  vary <- covariates[vapply(d[covariates],
                            function(v) length(unique(v)) > 1, logical(1))]
  terms <- c("exposure", vary)
  fv <- terms[vapply(d[terms], is.factor, logical(1))]
  contr <- setNames(rep(list("contr.treatment"), length(fv)), fv)
  m <- glm(reformulate(terms, response = outcome), data = d,
           family = binomial(), contrasts = contr)
  if (!m$converged) stop("model did not converge")
  m
}

est_table <- function(m, spec, cats) {
  b <- coef(m); se <- sqrt(diag(vcov(m))); z <- qnorm(0.975)
  if (spec$type == "cat") {
    lv <- m$xlevels$exposure
    pos <- match(paste0("exposure", lv[-1]), names(b))
    if (anyNA(pos)) stop("could not match exposure coefficients")
    res <- data.frame(category = lv,
                      OR  = c(1, exp(b[pos])),
                      LCI = c(NA, exp(b[pos] - z * se[pos])),
                      UCI = c(NA, exp(b[pos] + z * se[pos])),
                      ref = c(TRUE, rep(FALSE, length(pos))))
  } else {
    bb <- unname(b["exposure"]); ss <- unname(se["exposure"])
    res <- data.frame(category = cats, OR = exp(bb),
                      LCI = exp(bb - z * ss), UCI = exp(bb + z * ss),
                      ref = FALSE)
  }
  data.frame(category = cats) %>%
    left_join(res, by = "category") %>%
    mutate(est = fmt_est(OR, LCI, UCI, ref %in% TRUE))
}

p_interaction <- function(d, outcome, var, omit) {
  tryCatch({
    dd <- d[!is.na(d[[var]]), , drop = FALSE] %>% droplevels()
    cov <- setdiff(lifestyle, omit)
    vary <- cov[vapply(dd[cov], function(v) length(unique(v)) > 1, logical(1))]
    m0 <- glm(reformulate(c("exposure", var, vary), response = outcome),
              data = dd, family = binomial())
    m1 <- glm(reformulate(c(paste0("exposure*", var), vary), response = outcome),
              data = dd, family = binomial())
    anova(m0, m1, test = "Chisq")[2, "Pr(>Chi)"]
  }, error = function(e) NA_real_)
}

numeric_rows <- list()
size_rows <- list()

run_one <- function(spec, outcome) {
  d <- dat
  x <- numeric_codes(d[[spec$var]], spec$var)
  if (spec$type == "cat") {
    lv <- if (is.null(spec$levels)) sort(unique(x[!is.na(x)])) else spec$levels
    lb <- if (is.null(spec$labels)) as.character(lv) else spec$labels
    check_codes(x, lv, spec$var)
    d$exposure <- factor(x, levels = lv, labels = lb)
    cats <- lb
  } else {
    d$exposure <- if (isTRUE(spec$per_sd)) x / sd(x, na.rm = TRUE) else x
    cats <- spec$unit_label
  }
  d <- d[complete.cases(d[, c(outcome, "exposure", lifestyle)]), , drop = FALSE]
  d <- droplevels(d)
  ref <- if (spec$type == "cat") cats[1] else NULL
  
  m1 <- fit_glm(d, outcome, demographic, ref)
  m2 <- fit_glm(d, outcome, lifestyle, ref)
  e1 <- est_table(m1, spec, cats)
  e2 <- est_table(m2, spec, cats)
  
  if (spec$type == "cat") {
    cnt <- d %>% group_by(exposure, .drop = FALSE) %>%
      summarise(N = n(), cases = sum(.data[[outcome]] == 1), .groups = "drop") %>%
      mutate(category = as.character(exposure))
    n_txt <- data.frame(category = cats) %>% left_join(cnt, by = "category") %>%
      mutate(N = replace_na(N, 0L), cases = replace_na(cases, 0L),
             n_txt = sprintf("%d/%d", cases, N))
    n_txt <- n_txt$n_txt
  } else {
    n_txt <- sprintf("%d/%d", sum(d[[outcome]] == 1), nrow(d))
  }
  
  overall <- data.frame(category = cats, n_txt = n_txt,
                        M1 = e1$est, M2 = e2$est)
  
  strat <- list(); pint <- c()
  for (sn in names(strat_defs)) {
    if (identical(spec$skip, sn)) next
    sdef <- strat_defs[[sn]]
    strat[[sn]] <- lapply(setNames(sdef$levels, sdef$levels), function(l) {
      sub <- droplevels(d[which(d[[sdef$var]] == l), , drop = FALSE])
      tryCatch({
        ms <- fit_glm(sub, outcome, setdiff(lifestyle, sdef$omit), ref)
        es <- est_table(ms, spec, cats)
        numeric_rows[[length(numeric_rows) + 1]] <<- data.frame(
          measure = spec$label, outcome = outcomes[[outcome]],
          scope = paste(sn, l, sep = ": "), category = es$category,
          OR = es$OR, LCI = es$LCI, UCI = es$UCI)
        es$est
      }, error = function(e) rep("Not estimable", length(cats)))
    })
    pint[sn] <- p_interaction(d, outcome, sdef$var, sdef$omit)
  }
  
  for (nm in c("Model 1", "Model 2")) {
    e <- if (nm == "Model 1") e1 else e2
    numeric_rows[[length(numeric_rows) + 1]] <<- data.frame(
      measure = spec$label, outcome = outcomes[[outcome]], scope = nm,
      category = e$category, OR = e$OR, LCI = e$LCI, UCI = e$UCI)
  }
  size_rows[[length(size_rows) + 1]] <<- data.frame(
    measure = spec$label, outcome = outcomes[[outcome]], N = nrow(d),
    cases = sum(d[[outcome]] == 1), noncases = sum(d[[outcome]] == 0))
  
  list(cats = cats, overall = overall, strat = strat, pint = pint)
}

results <- list()
for (s in specs) {
  results[[s$id]] <- list()
  for (o in names(outcomes)) {
    message("Running: ", s$label, " / ", outcomes[[o]])
    results[[s$id]][[o]] <- run_one(s, o)
  }
}

print(as.data.frame(bind_rows(size_rows)), row.names = FALSE)
write.csv(bind_rows(numeric_rows), "output/table6_numeric_results.csv",
          row.names = FALSE)
write.csv(bind_rows(size_rows), "output/table6_sample_sizes.csv",
          row.names = FALSE)

# ---------------- display tables ----------------
mk_row <- function(label, vals, type) {
  df <- as.data.frame(as.list(vals), stringsAsFactors = FALSE)
  names(df) <- paste0("v", seq_along(vals))
  cbind(category = label, df, type = type, stringsAsFactors = FALSE)
}

stack_rows <- function(items, k) {
  out <- list(); last <- ""
  for (it in items) {
    if (is.null(it)) next
    if (it$section != last) {
      out[[length(out) + 1]] <- mk_row(it$section, rep("", k), "section")
      last <- it$section
    }
    out[[length(out) + 1]] <- mk_row(it$label, it$head, "spec")
    out[[length(out) + 1]] <- cbind(it$data, type = "data",
                                    stringsAsFactors = FALSE)
  }
  bind_rows(out)
}

build_overall <- function(s) {
  ob <- results[[s$id]]$obesity_status$overall
  di <- results[[s$id]]$diabetes_binary$overall
  list(section = s$section, label = s$label, head = rep("", 6),
       data = data.frame(category = ob$category, v1 = ob$n_txt, v2 = ob$M1,
                         v3 = ob$M2, v4 = di$n_txt, v5 = di$M1, v6 = di$M2,
                         stringsAsFactors = FALSE))
}

build_strat <- function(s, sn) {
  if (identical(s$skip, sn)) return(NULL)
  lv <- strat_defs[[sn]]$levels
  cols <- list(); head <- c()
  for (o in names(outcomes)) {
    r <- results[[s$id]][[o]]
    for (l in lv) cols[[length(cols) + 1]] <- r$strat[[sn]][[l]]
    cols[[length(cols) + 1]] <- rep("", length(r$cats))
    head <- c(head, rep("", length(lv)), fmt_p(r$pint[[sn]]))
  }
  names(cols) <- paste0("v", seq_along(cols))
  cats <- results[[s$id]][[names(outcomes)[1]]]$cats
  list(section = s$section, label = s$label, head = head,
       data = cbind(data.frame(category = cats, stringsAsFactors = FALSE),
                    as.data.frame(cols, stringsAsFactors = FALSE)))
}

make_word_table <- function(body, hdr, spanners, widths, notes) {
  k <- length(hdr)
  sec_rows  <- which(body$type == "section")
  spec_rows <- which(body$type == "spec")
  body <- body %>% select(-type)
  
  ft <- flextable(body)
  ft <- set_header_labels(
    ft, values = setNames(as.list(c("Sleep measure", hdr)),
                          c("category", paste0("v", seq_len(k)))))
  ft <- add_header_row(ft, values = c("", spanners),
                       colwidths = c(1, widths))
  ft %>%
    theme_booktabs() %>%
    font(fontname = "Arial", part = "all") %>%
    fontsize(size = 7.5, part = "all") %>%
    bold(part = "header") %>%
    bold(i = sec_rows, part = "body") %>%
    bg(i = sec_rows, bg = "#D9D9D9", part = "body") %>%
    bold(i = spec_rows, part = "body") %>%
    italic(i = spec_rows, part = "body") %>%
    bg(i = spec_rows, bg = "#EEEEEE", part = "body") %>%
    align(j = 2:(k + 1), align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all") %>%
    valign(valign = "center", part = "all") %>%
    padding(padding = 3, part = "all") %>%
    add_footer_lines(values = notes) %>%
    fontsize(size = 7, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
}

common_notes <- c(
  "Model 1: sleep measure + age, sex, centre and education.",
  paste("Model 2: Model 1 + smoking, WCRF score without the BMI/body-fatness",
        "component, and continuous UVI."),
  paste("SHSS is not adjusted for because it is the exposure or is built from",
        "the components analysed."),
  "Missing smoking is a separate category; other missing values are excluded.",
  "OR = odds ratio; CI = Wald 95% confidence interval; ref = reference."
)

tab_a <- make_word_table(
  stack_rows(lapply(specs, build_overall), 6),
  hdr = rep(c("Cases/N", "Model 1 OR (95% CI)", "Model 2 OR (95% CI)"), 2),
  spanners = c("Obesity", "Diabetes"), widths = c(3, 3),
  notes = c(common_notes,
            paste("Continuous measures are per unit as labelled; Cases/N shows",
                  "all participants in the analysis sample.")))

tab_b <- make_word_table(
  stack_rows(lapply(specs, build_strat, sn = "sex"), 6),
  hdr = rep(c("Men", "Women", "P interaction"), 2),
  spanners = c("Obesity", "Diabetes"), widths = c(3, 3),
  notes = c("Stratified models use Model 2 without the sex covariate.",
            paste("P interaction: likelihood-ratio test of sleep measure x sex",
                  "(shown on each measure's heading row)."),
            common_notes[4:5]))

tab_c <- make_word_table(
  stack_rows(lapply(specs, build_strat, sn = "chronotype"), 8),
  hdr = rep(c("Morning", "Intermediate", "Evening", "P interaction"), 2),
  spanners = c("Obesity", "Diabetes"), widths = c(4, 4),
  notes = c("Stratified models use Model 2.",
            paste("P interaction: likelihood-ratio test of sleep measure x",
                  "chronotype. Chronotype is not stratified by itself."),
            "Participants missing chronotype are excluded from this table.",
            common_notes[4:5]))

landscape <- prop_section(
  page_size = page_size(orient = "landscape", width = 8.27, height = 11.69),
  page_margins = page_mar(top = 0.5, bottom = 0.5, left = 0.4, right = 0.4))

doc <- read_docx()
doc <- body_set_default_section(doc, landscape)
doc <- body_add_par(doc, paste("Table 6A. Associations of sleep measures with",
                               "obesity and diabetes"), style = "Normal")
doc <- body_add_flextable(doc, tab_a)
doc <- body_add_break(doc)
doc <- body_add_par(doc, paste("Table 6B. Associations of sleep measures with",
                               "obesity and diabetes, stratified by sex (Model 2)"),
                    style = "Normal")
doc <- body_add_flextable(doc, tab_b)
doc <- body_add_break(doc)
doc <- body_add_par(doc, paste("Table 6C. Associations of sleep measures with",
                               "obesity and diabetes, stratified by chronotype",
                               "(Model 2)"), style = "Normal")
doc <- body_add_flextable(doc, tab_c)
print(doc, target = "output/Table6_sleep_obesity_diabetes.docx")

tab_a; tab_b; tab_c