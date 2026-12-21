# Requirements
source(file.path("functions.R"))

required_packages <- c(
  "dplyr", "haven", "readr")
library(haven)
library(dplyr)
library(tidyr)
library(nnet)
library(splines)
library(broom)
library(labelled)


# Read in data
data_dir <- "data"
original_dir <- file.path(data_dir, "original_database")

read_dta_checked <- function(path, encoding = "windows-1252") {
  if (!file.exists(path)) {
    stop("File not found: ", normalizePath(path, mustWork = FALSE))
  }
  
  message("Reading: ", path)
  
  haven::read_dta(
    file = path,
    encoding = encoding
  )
}

base_cohort <- read_dta_checked(
  "data/raw/base_cohort.dta"
)

sleep_variables <- read_dta_checked(
  "data/raw/sleep_variables.dta"
) 

# get overlapping variables
 overlap_vars <- intersect(
       names(base_cohort),
       names(sleep_variables)
   ) %>%
       setdiff("id_study")
 
# drop overlapping variables, keep cohort ones (more complete observations)
sleep_variables_clean <- sleep_variables %>%
   select(-any_of(overlap_vars))

alan_variables <- read_dta_checked(
  "data/raw/alan_variables.dta"
)

# remove overlapping alan vars as well
overlap_alan <- intersect(
  names(base_cohort),
  names(alan_variables)
) %>%
  setdiff("id_study")

alan_variables_clean <- alan_variables %>%
  select(-any_of(overlap_alan))

# ---- WCRF score components ----

wcrf_variables <- read_dta_checked(
  "data/raw/wcrf_score_nov2017.dta"
)

wcrf_variables_clean <- wcrf_variables %>%
  select(
    id_study,
    bd_dieta,
    score_bmi2_v2,
    score_AF1,
    score_ED,
    score_sugardrinks,
    score_weightgain,
    score_vegnonstar1frunozu,
    score_fiber,
    score_plantfoods,
    score_redprocmeat,
    score_alcoholA
  )

stopifnot(!anyDuplicated(wcrf_variables_clean$id_study))

family_history_raw <- read_dta_checked(
  "data/raw/family_history_variables.dta"
)

# pivot family history to get one row per id
family_history <- family_history_raw %>%
  mutate(
    j6_diabetes_clean = case_when(
      j6_diabetes %in% c(0, 9) ~ NA_real_,
      j6_diabetes == 1 ~ 1,
      j6_diabetes == 2 ~ 0,
      TRUE ~ NA_real_
    )
  ) %>%
  group_by(id_study) %>%
  summarise(
    fam_history_diabetes = if (
      all(is.na(j6_diabetes_clean))
    ) NA_real_ else max(j6_diabetes_clean, na.rm = TRUE),
    .groups = "drop"
  )

# create master dataset
master <- base_cohort %>%
  left_join(sleep_variables_clean, by = "id_study") %>%
  left_join(alan_variables_clean, by = "id_study") %>%
  left_join(family_history, by = "id_study") %>%
  left_join(wcrf_variables_clean, by = "id_study")

stopifnot(nrow(master) == nrow(base_cohort))
stopifnot(!anyDuplicated(master$id_study))

# ---- Derive WCRF dietary score without BMI ----

master <- master %>%
  mutate(
    score_WCRF_dietary_nobmi = rowSums(
      across(c(
        score_AF1,
        score_weightgain,
        score_plantfoods,
        score_redprocmeat,
        score_alcoholA
      )),
      na.rm = FALSE
    )
  )

# ---- Validate WCRF scores ----

wcrf_validation <- master %>%
  filter(bd_dieta == 1) %>%
  mutate(
    score_WCRF_simple_check = rowSums(
      across(c(
        score_bmi2_v2,
        score_AF1,
        score_weightgain,
        score_plantfoods,
        score_redprocmeat,
        score_alcoholA
      )),
      na.rm = FALSE
    ),
    diff_original = score_WCRF_simple - score_WCRF_simple_check,
    diff_nobmi = score_WCRF_dietary_nobmi -
      (score_WCRF_simple - score_bmi2_v2)
  )

wcrf_validation %>%
  summarise(
    n_with_diet_data = n(),
    n_original_both = sum(!is.na(diff_original)),
    n_original_exact = sum(abs(diff_original) < 1e-8, na.rm = TRUE),
    max_abs_diff_original = max(abs(diff_original), na.rm = TRUE),
    n_nobmi_both = sum(!is.na(diff_nobmi)),
    n_nobmi_exact = sum(abs(diff_nobmi) < 1e-8, na.rm = TRUE),
    max_abs_diff_nobmi = max(abs(diff_nobmi), na.rm = TRUE)
  )

# ============================================================
# Build separate analysis datasets
# ============================================================

eligible <- master %>%
  filter(
    as.numeric(haven::zap_labels(tipocancer)) == 0,
    is.na(nightever) |
      as.numeric(haven::zap_labels(nightever)) != 1
  )

indoor_dat <- eligible

outdoor_dat <- eligible %>%
  filter(area %in% c("BCN", "Madrid"))

stopifnot(nrow(indoor_dat) == 3420)
stopifnot(nrow(outdoor_dat) == 1475)

# Create derived variables before selecting/renaming them
indoor_dat <- prepare_analysis_data(indoor_dat)
outdoor_dat <- prepare_analysis_data(outdoor_dat)

# ============================================================
# Final analysis datasets
# ============================================================

required_vars <- c(
  "id_study", "nightever", "area",
  "a3_sexe", "a4_edat", "education_basic_final",
  "score_SE", "bmi_actual", "diabetes", "waist_hip",
  "g13_tiempo_dormir", "g14_problemas_sue_o",
  "g15_list_probl_medic", "g20_siesta", "g21_tiempo_siesta",
  
  "a2a_hora_apagar_luces", "a2b_min_apagar_luces",
  "a3_min_conciliar", "a4a_hora_despertar",
  "a4b_min_despertar", "a8a_hora_apagar_luces",
  "a8b_min_apagar_luces", "a9_min_conciliar",
  "a10a_hora_despertar", "a10b_min_despertar",
  
  "fumador_presente",
  "mets_act_10_2_total_rec",
  "gra_fruits", "gra_vegetables", "t_energy",
  
  "bd_dieta",
  "score_WCRF_simple",
  "score_bmi2_v2",
  "score_AF1",
  "score_ED",
  "score_sugardrinks",
  "score_weightgain",
  "score_vegnonstar1frunozu",
  "score_fiber",
  "score_plantfoods",
  "score_redprocmeat",
  "score_alcoholA",
  "score_WCRF_dietary_nobmi",
  
  "uvi_longest", "ndvi_500_longest",
  "msf", "msf_c3", "msf_c5",
  "indoorlight_lab",
  "msibg_current", "msibg_longest",
  "msigr_longest", "impmsigr_longest",
  "vlggr_longest", "impvlggr_longest",
  "melgr_longest", "impmelgr_longest",
  
  "msw", "sdw", "sjlrel",
  "sow", "sof", "sl_group",
  "fam_history_diabetes"
)

derived_vars <- c(
  "centre_num", "diabetes_new", "WHR_cat",
  "bmi_WHO", "bmi_2", "bmi_3", "bmi_cat", "obesity",
  "sleep_cat", "sleep_cat_3", "bedtime_group",
  "siesta_general", "siesta_60", "siesta_frecat",
  "siesta_ultimate",
  "MSIbg_group_c", "MSIbg_group_l",
  "MSIgr_group_l", "ImpMSIgr_group_l",
  "Melgr_group_l", "ImpMelgr_group_l",
  "ALAN_combined_norm", "ALAN_combined_cat",
  "SHSS", "SHSS_group",
  "sl_mean", "sleep_latency_w", "sleep_latency_f",
  "bed_time_new", "sjl_abs",
  "gra_fruits_group", "gra_vegetables_group",
  "t_energy_group", "uvi_longest_group",
  "score_WCRF_dietary_nobmi"
)

final_vars <- unique(c(required_vars, derived_vars))


indoor_final <- build_final_dataset(indoor_dat)
outdoor_final <- build_final_dataset(outdoor_dat)

indoor_mi  <- build_mi_dataset(indoor_final)
outdoor_mi <- build_mi_dataset(outdoor_final)

# check sizes and the variables to impute
sapply(list(indoor = indoor_mi, outdoor = outdoor_mi), nrow)
sapply(
  indoor_mi[c("simplified_healthy_sleep_score", "score_WCRF_dietary_nobmi", "uvi")],
  \(x) sum(is.na(x))
)



# ============================================================
# Save datasets
# ============================================================

saveRDS(master,       file = "data/master_analysis.rds")   # optional
saveRDS(indoor_final,  file = "data/cleaned_analysis_data_indoor.rds")
saveRDS(outdoor_final, file = "data/cleaned_analysis_data_outdoor.rds")
saveRDS(indoor_mi,     file = "data/mi_input_indoor.rds")
saveRDS(outdoor_mi,    file = "data/mi_input_outdoor.rds")