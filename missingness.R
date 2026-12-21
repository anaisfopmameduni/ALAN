library(dplyr); library(haven)

num  <- function(x) as.numeric(as.character(zap_labels(x)))
tert <- function(x) {
  q <- quantile(x, c(1/3, 2/3), na.rm = TRUE)
  cut(x, c(-Inf, q, Inf), labels = c("Lowest tertile", "Middle tertile", "Highest tertile"))
}

vars <- c("obesity_status", "diabetes_binary", "age_years", "sex", "centre", "education",
          "smoking_status", "score_WCRF_dietary_nobmi", "uvi", "simplified_healthy_sleep_score")

prep <- function(path, expo, make_exposure) {
  d <- readRDS(path) |>
    mutate(across(all_of(c(vars, expo)), num),
           smoking_status = ifelse(smoking_status == 9, NA, smoking_status),
           exposure = make_exposure(.data[[expo]])) |>
    filter(!is.na(exposure), !is.na(smoking_status), !is.na(education))
  
  q <- quantile(d$uvi, c(1/3, 2/3), na.rm = TRUE)
  uvi_t <- as.character(cut(d$uvi, c(-Inf, q, Inf), labels = c("T1", "T2", "T3")))
  s <- d$simplified_healthy_sleep_score
  s_lv <- as.character(sort(unique(s[!is.na(s)])))
  
  d |> mutate(
    uvi_cat  = factor(ifelse(is.na(uvi_t), "Missing", uvi_t), levels = c("T1", "T2", "T3", "Missing")),
    shss_cat = factor(ifelse(is.na(s), "Missing", as.character(s)), levels = c(s_lv, "Missing")))
}

fit_both <- function(d, outcome, label, section) {
  f_cc  <- reformulate(c(base, "uvi", "simplified_healthy_sleep_score"), outcome)
  f_cat <- reformulate(c(base, "uvi_cat", "shss_cat"), outcome)
  one <- function(f, dat, name) {
    m <- glm(f, data = dat, family = binomial)
    b <- coef(m); s <- sqrt(diag(vcov(m)))
    k <- grep("^exposure", names(b))
    data.frame(section = section, outcome = label, category = sub("exposure", "", names(b)[k]),
               method = name, N = nobs(m),
               OR = exp(b[k]), LCI = exp(b[k] - 1.96 * s[k]), UCI = exp(b[k] + 1.96 * s[k]),
               row.names = NULL)
  }
  d_obs <- d |> filter(uvi_cat != "Missing", shss_cat != "Missing") |> droplevels()
  rbind(one(f_cc,  d,     "Complete case (continuous)"),
        one(f_cat, d_obs, "Complete case (categorised)"),
        one(f_cat, d,     "Missing category"))
}
indoor <- prep("data/cleaned_analysis_data_indoor.rds", "indoor_alan",
               \(x) factor(x, levels = 1:4, labels = c("Total darkness", "Almost dark", "Tenuous", "Bright")))
outdoor <- prep("data/cleaned_analysis_data_outdoor.rds", "ms_gr_longest", tert)

res <- bind_rows(lapply(c("obesity_status", "diabetes_binary"), function(o) {
  lab <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")[[o]]
  rbind(fit_both(indoor, o, lab, "Indoor ALAN"), fit_both(outdoor, o, lab, "Outdoor ALAN"))
}))

out <- res |>
  mutate(est = sprintf("%.2f (%.2f, %.2f)", OR, LCI, UCI)) |>
  select(section, outcome, category, method, N, est) |>
  tidyr::pivot_wider(names_from = method, values_from = c(N, est))

dir.create("output", showWarnings = FALSE)
write.csv(res, "output/sensitivity_missing_indicator_numeric.csv", row.names = FALSE)
print(out, width = Inf)

# with imputation
library(mice); library(dplyr); library(tidyr)

impute_fit <- function(d, outcome, label, section, m = 30) {
  dd <- d |>
    filter(!is.na(.data[[outcome]])) |>
    transmute(y = .data[[outcome]], exposure, age_years,
              sex = factor(sex), centre = factor(centre),
              education = factor(education), smoking_status = factor(smoking_status),
              wcrf = score_WCRF_dietary_nobmi, uvi,
              shss = simplified_healthy_sleep_score)
  
  imp  <- mice(dd, m = m, maxit = 10, seed = 2026, printFlag = FALSE)
  fits <- with(imp, glm(y ~ exposure + age_years + sex + centre + education +
                          smoking_status + wcrf + uvi + shss, family = binomial))$analyses
  
  est <- sapply(fits, coef)
  vr  <- sapply(fits, function(f) diag(vcov(f)))
  k   <- grep("^exposure", rownames(est))
  if (length(k) == 0) stop("No exposure coefficients found: ", paste(rownames(est), collapse = ", "))
  
  qbar <- rowMeans(est[k, , drop = FALSE])
  ubar <- rowMeans(vr[k, , drop = FALSE])
  b    <- apply(est[k, , drop = FALSE], 1, var)
  tvar <- ubar + (1 + 1 / m) * b
  df   <- (m - 1) * (1 + ubar / ((1 + 1 / m) * b))^2
  tq   <- qt(0.975, df)
  
  data.frame(section = section, outcome = label,
             category = sub("exposure", "", names(qbar)),
             method = "Multiple imputation", N = nrow(dd),
             OR = exp(qbar), LCI = exp(qbar - tq * sqrt(tvar)), UCI = exp(qbar + tq * sqrt(tvar)),
             row.names = NULL)
}

res_mi <- bind_rows(lapply(c("obesity_status", "diabetes_binary"), function(o) {
  lab <- c(obesity_status = "Obesity", diabetes_binary = "Diabetes")[[o]]
  rbind(impute_fit(indoor,  o, lab, "Indoor ALAN"),
        impute_fit(outdoor, o, lab, "Outdoor ALAN"))
}))

res_all <- bind_rows(res, res_mi)

out_all <- res_all |>
  mutate(est = sprintf("%.2f (%.2f, %.2f)", OR, LCI, UCI)) |>
  select(section, outcome, category, method, N, est) |>
  pivot_wider(names_from = method, values_from = c(N, est))

write.csv(res_all, "output/sensitivity_all_methods_numeric.csv", row.names = FALSE)
print(select(out_all, section, outcome, category, starts_with("est_")), width = Inf)
print(select(out_all, section, outcome, category, starts_with("N_")), width = Inf)


