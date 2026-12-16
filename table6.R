# ============================================================
# Table 6: sleep (SHSS, its components, other scores/domains) and
# obesity / diabetes. Same Models 1 and 2 as the ALAN tables;
# stratified by sex and chronotype (Model 2).
#
# Model 1: age, sex, centre, education
# Model 2: Model 1 + smoking, WCRF score (no BMI component), UVI
# (Model 3 is not used: it adds SHSS, which is the exposure here.)
#
# Output: output/Table6_sleep.docx, output/table6_*.csv
# ============================================================

library(dplyr)
library(tidyr)
library(haven)
library(flextable)
library(officer)

dat_path <- "data/cleaned_analysis_data_indoor.rds"
dat0 <- readRDS(dat_path)
dir.create("output", recursive = TRUE, showWarnings = FALSE)

outcomes <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")

demographic_covariates <- c("age_years", "sex", "centre", "education")
model_covariates <- list(
  Model1 = demographic_covariates,
  Model2 = c(demographic_covariates, "smoking_status",
             "score_WCRF_dietary_nobmi", "uvi")
)
all_covariates <- model_covariates$Model2

# ---------------- sleep exposures ----------------
# type: "categorical" (levels/labels/ref optional; auto from data if NULL)
#       "continuous"  (OR per `scale` units)
sleep_specs <- list(
  list(label = "SHSS groups", candidates = "simplified_healthy_sleep_group",
       type = "categorical", levels = 0:2,
       labels = c("Optimal sleep (SHSS = 0)", "Slightly unhealthy (SHSS = 1)",
                  "Unhealthy (SHSS >= 2)")),
  list(label = "SHSS, continuous", candidates = "simplified_healthy_sleep_score",
       type = "continuous", scale = 1, unit = "per 1 point"),
  list(label = "Sleep duration", candidates = "sleep_duration_category",
       type = "categorical", levels = 1:3,
       labels = c("Short", "Optimal", "Long"), ref = 2),
  list(label = "Sleep problems", candidates = "sleep_problems",
       type = "categorical", levels = 0:1,
       labels = c("No", "Yes"), ref = 0),
  list(label = "Sleep medication", candidates = "sleep_medication",
       type = "categorical", levels = 0:1,
       labels = c("No", "Yes"), ref = 0),
  list(label = "Long nap (>= 60 min)", candidates = c("siesta_60", "siesta_ultimate"),
       type = "categorical", levels = 0:1,
       labels = c("No", "Yes"), ref = 0)
  # ---- add other sleep score and sleep domains here, e.g.:
  # list(label = "<other sleep score>", candidates = "<variable>",
  #      type = "continuous", scale = 1, unit = "per 1 point"),
  # list(label = "<domain>", candidates = "<variable>", type = "categorical",
  #      levels = NULL, labels = NULL, ref = NULL)
)

# ---------------- helpers ----------------
numeric_codes <- function(x, variable) {
  if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
  if (is.factor(x)) x <- as.character(x)
  r <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & is.na(r))) stop(variable, " contains non-numeric labels.")
  r
}
missing_category <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "9"] <- "Missing"
  factor(x, levels = c(sort(setdiff(unique(x), "Missing")), "Missing"))
}
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_est <- function(or, lci, uci, is_ref) {
  r <- rep("Not estimable", length(or))
  ok <- is.finite(or) & is.finite(lci) & is.finite(uci)
  r[ok] <- sprintf("%.2f (%.2f, %.2f)", or[ok], lci[ok], uci[ok])
  r[is_ref] <- "1.00 (ref)"
  r
}

# ---------------- prepare covariates ----------------
required <- unique(c("participant_id", names(outcomes), all_covariates, "chronotype_3"))
stopifnot(all(required %in% names(dat0)))
stopifnot(!anyNA(dat0$participant_id), !anyDuplicated(dat0$participant_id))

dat <- dat0
for (v in setdiff(required, "participant_id")) dat[[v]] <- numeric_codes(dat[[v]], v)
dat <- dat %>%
  mutate(
    sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
    centre = factor(centre),
    education = factor(education, levels = 1:4,
                       labels = c("Less than primary school", "Primary school",
                                  "Secondary school", "University")),
    smoking_status = missing_category(smoking_status),
    chronotype = factor(chronotype_3, levels = 1:3,
                        labels = c("Morning", "Intermediate", "Evening"))
  )

# ---------------- build one exposure ----------------
make_exposure <- function(d, spec) {
  v <- intersect(spec$candidates, names(d))[1]
  if (is.na(v)) {
    warning("Skipping '", spec$label, "': none of ",
            paste(spec$candidates, collapse = ", "), " found.")
    return(NULL)
  }
  x <- numeric_codes(d[[v]], v)
  cat("\n====", spec$label, "(", v, ") ====\n"); print(table(x, useNA = "ifany"))
  if (spec$type == "continuous") {
    d$exposure <- x / spec$scale
    lv <- spec$unit
  } else {
    lv_codes <- if (is.null(spec$levels)) sort(unique(x[!is.na(x)])) else spec$levels
    lb <- if (is.null(spec$labels)) as.character(lv_codes) else spec$labels
    ref <- if (is.null(spec$ref)) lv_codes[1] else spec$ref
    ord <- c(ref, setdiff(lv_codes, ref))
    d$exposure <- factor(x, levels = ord, labels = lb[match(ord, lv_codes)])
    lv <- levels(d$exposure)
  }
  list(data = d, level_names = lv, is_cont = spec$type == "continuous")
}

# ---------------- model helpers ----------------
fit_glm <- function(d, outcome, covs) {
  covs <- covs[vapply(d[covs], function(x) length(unique(x)) > 1, logical(1))]
  m <- glm(reformulate(c("exposure", covs), response = outcome),
           data = d, family = binomial)
  if (!m$converged) stop("Model did not converge.")
  m
}

extract_or <- function(m, lv, is_cont) {
  b <- coef(m); se <- sqrt(diag(vcov(m))); z <- qnorm(0.975)
  if (is_cont) {
    i <- match("exposure", names(b))
    data.frame(level = lv, level_i = 1, is_ref = FALSE, OR = exp(b[i]),
               LCI = exp(b[i] - z * se[i]), UCI = exp(b[i] + z * se[i]),
               row.names = NULL)
  } else {
    pos <- match(paste0("exposure", lv[-1]), names(b))
    data.frame(level = lv, level_i = seq_along(lv),
               is_ref = c(TRUE, rep(FALSE, length(lv) - 1)),
               OR = c(1, exp(b[pos])),
               LCI = c(NA, exp(b[pos] - z * se[pos])),
               UCI = c(NA, exp(b[pos] + z * se[pos])), row.names = NULL)
  }
}

strat_specs <- list(
  Sex        = list(var = "sex", levels = c("Male", "Female"), omit = "sex"),
  Chronotype = list(var = "chronotype",
                    levels = c("Morning", "Intermediate", "Evening"),
                    omit = character(0))
)

# ---------------- run everything ----------------
main_res <- list(); strat_res <- list(); int_res <- list()

for (i in seq_along(sleep_specs)) {
  spec <- sleep_specs[[i]]
  ex <- make_exposure(dat, spec)
  if (is.null(ex)) next
  lv <- ex$level_names
  
  for (o in names(outcomes)) {
    d <- ex$data[complete.cases(ex$data[, c(o, "exposure", all_covariates)]), ] %>%
      droplevels()
    if (!setequal(unique(d[[o]]), c(0, 1))) { warning("No cases/non-cases: ", spec$label); next }
    if (!ex$is_cont && nlevels(d$exposure) < 2) { warning("<2 levels: ", spec$label); next }
    lv_used <- if (ex$is_cont) lv else levels(d$exposure)
    
    # main models (identical sample for Models 1 and 2)
    for (mn in names(model_covariates)) {
      m <- fit_glm(d, o, model_covariates[[mn]])
      main_res[[length(main_res) + 1]] <- extract_or(m, lv_used, ex$is_cont) %>%
        mutate(spec_i = i, spec = spec$label, outcome = outcomes[[o]],
               model = mn, N = nobs(m))
    }
    
    # stratified analyses (Model 2) and interaction tests
    for (sn in names(strat_specs)) {
      ss <- strat_specs[[sn]]
      covs <- setdiff(model_covariates$Model2, ss$omit)
      
      p_int <- tryCatch({
        dd <- d[!is.na(d[[ss$var]]), ] %>% droplevels()
        cv <- setdiff(covs, ss$var)
        cv <- cv[vapply(dd[cv], function(x) length(unique(x)) > 1, logical(1))]
        m0 <- glm(reformulate(c("exposure", ss$var, cv), o), data = dd, family = binomial)
        m1 <- glm(reformulate(c(paste0("exposure * ", ss$var), cv), o),
                  data = dd, family = binomial)
        anova(m0, m1, test = "Chisq")$`Pr(>Chi)`[2]
      }, error = function(e) NA_real_)
      int_res[[length(int_res) + 1]] <- data.frame(
        spec_i = i, spec = spec$label, outcome = outcomes[[o]],
        stratifier = sn, p_int = p_int)
      
      for (sg in ss$levels) {
        ds <- d[!is.na(d[[ss$var]]) & as.character(d[[ss$var]]) == sg, ] %>% droplevels()
        res <- tryCatch({
          if (!setequal(unique(ds[[o]]), c(0, 1))) stop("no cases/non-cases")
          if (!ex$is_cont && levels(ds$exposure)[1] != lv[1]) stop("reference absent")
          m <- fit_glm(ds, o, covs)
          extract_or(m, lv_used, ex$is_cont) %>% mutate(N = nobs(m))
        }, error = function(e) {
          warning(spec$label, " / ", o, " / ", sg, ": ", conditionMessage(e))
          data.frame(level = lv_used, level_i = seq_along(lv_used), is_ref = FALSE,
                     OR = NA_real_, LCI = NA_real_, UCI = NA_real_, N = NA_integer_)
        })
        strat_res[[length(strat_res) + 1]] <- res %>%
          mutate(spec_i = i, spec = spec$label, outcome = outcomes[[o]],
                 stratifier = sn, stratum = sg)
      }
    }
  }
}

main_long  <- bind_rows(main_res)
strat_long <- bind_rows(strat_res)
int_long   <- bind_rows(int_res)
write.csv(main_long,  "output/table6_main_results.csv", row.names = FALSE)
write.csv(strat_long, "output/table6_stratified_results.csv", row.names = FALSE)
write.csv(int_long,   "output/table6_interaction_tests.csv", row.names = FALSE)

# ---------------- display tables ----------------
thin <- fp_border(color = "black", width = 0.75)

style_ft <- function(ft, hdr_rows) {
  ft %>%
    border_remove() %>%
    font(fontname = "Arial", part = "all") %>%
    fontsize(size = 7.5, part = "all") %>%
    bg(bg = "#D9D9D9", part = "header") %>%
    bold(part = "header") %>%
    bg(i = hdr_rows, bg = "#EEEEEE", part = "body") %>%
    bold(i = hdr_rows, part = "body") %>%
    align(align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all") %>%
    hline_top(border = thin, part = "header") %>%
    hline_bottom(border = thin, part = "header") %>%
    hline_bottom(border = thin, part = "body") %>%
    padding(padding = 3, part = "all") %>%
    font(fontname = "Arial", part = "footer") %>%
    fontsize(size = 7, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
}

assemble <- function(wide, hdr, cols) {
  to_chr <- function(x) {
    for (cn in cols) {
      if (!cn %in% names(x)) x[[cn]] <- ""
      x[[cn]] <- as.character(x[[cn]])
    }
    x
  }
  wide <- to_chr(wide)
  hdr  <- to_chr(hdr)
  
  bind_rows(
    hdr  %>% mutate(level_i = 0, type = "hdr"),
    wide %>% mutate(type = "data")
  ) %>%
    arrange(spec_i, level_i) %>%
    mutate(across(all_of(cols), ~ replace_na(.x, "")))
}

# ---- main table
main_wide <- main_long %>%
  mutate(est = fmt_est(OR, LCI, UCI, is_ref),
         col = paste(outcome, model, sep = "_")) %>%
  select(spec_i, level_i, level, col, est) %>%
  pivot_wider(names_from = col, values_from = est)

main_hdr <- main_long %>%
  distinct(spec_i, spec, outcome, N) %>%
  mutate(col = paste0(outcome, "_N")) %>%
  select(spec_i, spec, col, N) %>%
  pivot_wider(names_from = col, values_from = N) %>%
  mutate(level = spec) %>% select(-spec)

main_cols <- c("level", "Obesity_N", "Obesity_Model1", "Obesity_Model2",
               "Diabetes_N", "Diabetes_Model1", "Diabetes_Model2")
main_body <- assemble(main_wide, main_hdr, main_cols)

ft_main <- flextable(main_body[, main_cols]) %>%
  set_header_labels(level = "Sleep measure", Obesity_N = "N",
                    Obesity_Model1 = "Model 1", Obesity_Model2 = "Model 2",
                    Diabetes_N = "N", Diabetes_Model1 = "Model 1",
                    Diabetes_Model2 = "Model 2") %>%
  add_header_row(values = c("", "Obesity", "Diabetes"), colwidths = c(1, 3, 3)) %>%
  add_footer_lines(c(
    "Model 1: age, sex, centre and education. Model 2: Model 1 + smoking, WCRF score without the BMI/body-fatness component, and continuous UVI.",
    "Models 1 and 2 use identical participants within each sleep measure and outcome. Missing smoking is retained as a separate category.",
    "Results are odds ratios (95% CI). N is shown in each measure's header row."
  )) %>%
  style_ft(which(main_body$type == "hdr"))

# ---- stratified tables (one per outcome)
make_strat_table <- function(outcome_label) {
  s <- strat_long %>% filter(outcome == outcome_label)
  wide <- s %>%
    mutate(est = fmt_est(OR, LCI, UCI, is_ref)) %>%
    select(spec_i, level_i, level, stratum, est) %>%
    pivot_wider(names_from = stratum, values_from = est)
  p <- int_long %>% filter(outcome == outcome_label) %>%
    mutate(col = paste0("P_", stratifier), p = fmt_p(p_int)) %>%
    select(spec_i, spec, col, p) %>%
    pivot_wider(names_from = col, values_from = p) %>%
    mutate(level = spec) %>% select(-spec)
  cols <- c("level", "P_Sex", "P_Chronotype", "Male", "Female",
            "Morning", "Intermediate", "Evening")
  body <- assemble(wide, p, cols)
  flextable(body[, cols]) %>%
    set_header_labels(level = "Sleep measure", P_Sex = "Sex", P_Chronotype = "Chronotype") %>%
    add_header_row(values = c("", "P interaction", "Sex", "Chronotype"),
                   colwidths = c(1, 2, 2, 3)) %>%
    add_footer_lines(c(
      paste0("Outcome: ", outcome_label, ". Model 2 within each stratum (sex omitted within sex strata); odds ratios (95% CI)."),
      "P interaction: likelihood-ratio test of sleep measure x stratifier. Participants missing chronotype are excluded only from chronotype strata."
    )) %>%
    style_ft(which(body$type == "hdr"))
}
ft_obesity  <- make_strat_table("Obesity")
ft_diabetes <- make_strat_table("Diabetes")

# ---------------- Word export ----------------
landscape_section <- prop_section(
  page_size = page_size(orient = "landscape", width = 8.27, height = 11.69),
  page_margins = page_mar(top = 0.5, bottom = 0.5, left = 0.4, right = 0.4)
)
doc <- read_docx() %>% body_set_default_section(landscape_section)
doc <- doc %>%
  body_add_par("Table 6. Associations of sleep measures with obesity and diabetes", style = "Normal") %>%
  body_add_flextable(ft_main) %>% body_add_break() %>%
  body_add_par("Table 6 (stratified). Obesity, by sex and chronotype", style = "Normal") %>%
  body_add_flextable(ft_obesity) %>% body_add_break() %>%
  body_add_par("Table 6 (stratified). Diabetes, by sex and chronotype", style = "Normal") %>%
  body_add_flextable(ft_diabetes)
print(doc, target = "output/Table6_sleep.docx")

ft_main