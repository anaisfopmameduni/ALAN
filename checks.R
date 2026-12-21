library(dplyr); library(haven)

num <- function(x) as.numeric(as.character(zap_labels(x)))
ind <- readRDS("data/cleaned_analysis_data_indoor.rds")
out <- readRDS("data/cleaned_analysis_data_outdoor.rds")



shss_components <- c("sleep_duration", "sleep_problems", "siesta_ultimate")
wcrf_components <- c("score_AF1", "score_weightgain", "score_plantfoods",
                     "score_redprocmeat", "score_alcoholA")


## 1. Components of SHSS and WCRF
check_components <- function(dat, score, comps, label) {
  d <- dat |> mutate(across(all_of(c(score, comps)), num))
  score_na <- is.na(d[[score]])
  n_comp_na <- rowSums(is.na(d[comps]))
  cat("\n=====", label, "=====\n")
  print(data.frame(variable = comps, n_missing = colSums(is.na(d[comps])),
                   pct = round(100 * colMeans(is.na(d[comps])), 1)), row.names = FALSE)
  cat("\nScore missing:", sum(score_na), "\n")
  cat("Score missing vs. number of missing components:\n")
  print(table(score_missing = score_na, n_components_missing = n_comp_na))
  cat("\nAmong participants with score missing, how many are missing exactly one component:\n")
  print(table(n_components_missing = n_comp_na[score_na]))
}

for (nm in c("indoor", "outdoor")) {
  dat <- if (nm == "indoor") ind else out
  check_components(dat, "simplified_healthy_sleep_score", shss_components, paste(nm, "SHSS"))
  check_components(dat, "score_WCRF_dietary_nobmi",       wcrf_components, paste(nm, "WCRF"))
}

## 2. Missingness by centre
centre_tab <- function(dat, expo, label) {
  dat |>
    mutate(across(c(centre, uvi, simplified_healthy_sleep_score,
                    score_WCRF_dietary_nobmi, all_of(expo)), num)) |>
    group_by(centre) |>
    summarise(n = n(),
              uvi  = round(100 * mean(is.na(uvi)), 1),
              shss = round(100 * mean(is.na(simplified_healthy_sleep_score)), 1),
              wcrf = round(100 * mean(is.na(score_WCRF_dietary_nobmi)), 1),
              exposure = round(100 * mean(is.na(.data[[expo]])), 1)) |>
    (\(x) { cat("\n=====", label, "=====  % missing by centre\n"); print(x, n = Inf) })()
}
centre_tab(ind, "indoor_alan", "Indoor")
centre_tab(out, "ms_gr_longest", "Outdoor")

## 3. UVI missingness
uvi_check <- function(dat, expo, label) {
  d <- dat |> mutate(across(c(uvi, all_of(expo)), num))
  cat("\n=====", label, "UVI =====\n")
  print(table(uvi_missing = is.na(d$uvi), exposure_missing = is.na(d[[expo]])))
}
uvi_check(ind, "indoor_alan", "Indoor")
uvi_check(out, "ms_gr_longest", "Outdoor")

grep("uvi|lat|lon|coord|geo|resid|address|date|season|month", names(ind), ignore.case = TRUE, value = TRUE)