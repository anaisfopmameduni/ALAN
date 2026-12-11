# ============================================================
# Participant flowchart
# ============================================================

library(dplyr)
library(haven)
library(DiagrammeR)

# ------------------------------------------------------------
# Read source data for baseline exclusions
# ------------------------------------------------------------

requested <- haven::read_dta(
  "data/raw/base_cohort.dta",
  encoding = "latin1"
)

raw <- requested %>%
  mutate(
    tipocancer_code = as.numeric(haven::zap_labels(tipocancer)),
    nightever_code = as.numeric(haven::zap_labels(nightever))
  )

stopifnot(!anyNA(raw$id_study))
stopifnot(!anyDuplicated(raw$id_study))

n_source <- n_distinct(raw$id_study)

cancer_free <- raw %>%
  filter(tipocancer_code == 0)

n_cancer_free <- n_distinct(cancer_free$id_study)
n_cancer_cases_removed <- n_source - n_cancer_free

# Participants with missing night-work status are retained.
eligible <- cancer_free %>%
  filter(is.na(nightever_code) | nightever_code != 1)

n_eligible <- n_distinct(eligible$id_study)
n_night_workers_removed <- n_cancer_free - n_eligible

# ------------------------------------------------------------
# Read prepared analysis datasets
# ------------------------------------------------------------

indoor_dat <- readRDS("data/cleaned_analysis_data_indoor.rds")
outdoor_dat <- readRDS("data/cleaned_analysis_data_outdoor.rds")

stopifnot(
  all(c("participant_id", "bmi", "diabetes_original", "indoor_alan") %in%
        names(indoor_dat)),
  all(c("participant_id", "bmi", "diabetes_original", "ms_gr_longest") %in%
        names(outdoor_dat))
)

stopifnot(!anyNA(indoor_dat$participant_id))
stopifnot(!anyNA(outdoor_dat$participant_id))
stopifnot(!anyDuplicated(indoor_dat$participant_id))
stopifnot(!anyDuplicated(outdoor_dat$participant_id))

if (!setequal(eligible$id_study, indoor_dat$participant_id)) {
  stop(
    "The eligible baseline IDs and all-region indoor dataset IDs differ. ",
    "Resolve this difference before using a single shared exclusion node."
  )
}

stopifnot(all(outdoor_dat$participant_id %in% indoor_dat$participant_id))

# ------------------------------------------------------------
# Shared BMI/diabetes exclusion before the population split
# ------------------------------------------------------------

bmi_missing <- is.na(indoor_dat$bmi)
diabetes_missing <- is.na(indoor_dat$diabetes_original)

n_bmi_removed <- sum(bmi_missing)
n_diabetes_removed <- sum(diabetes_missing)
n_bmi_diabetes_removed <- sum(bmi_missing | diabetes_missing)

complete_outcome_ids <- indoor_dat$participant_id[!bmi_missing & !diabetes_missing]
n_after_bmi_diabetes <- length(complete_outcome_ids)

indoor_dat <- indoor_dat %>% filter(participant_id %in% complete_outcome_ids)
outdoor_dat <- outdoor_dat %>% filter(participant_id %in% complete_outcome_ids)

stopifnot(
  !anyNA(outdoor_dat$bmi),
  !anyNA(outdoor_dat$diabetes_original)
)

n_indoor <- n_distinct(indoor_dat$participant_id)
n_outdoor <- n_distinct(outdoor_dat$participant_id)

# ------------------------------------------------------------
# ALAN exclusions after the BMI/diabetes exclusion
# ------------------------------------------------------------

indoor_alan_missing <- sum(is.na(indoor_dat$indoor_alan))
indoor_alan_available <- n_indoor - indoor_alan_missing

outdoor_alan_missing <- sum(is.na(outdoor_dat$ms_gr_longest))
outdoor_alan_available <- n_outdoor - outdoor_alan_missing

# ------------------------------------------------------------
# Build flowchart
# ------------------------------------------------------------

f <- function(x) format(x, big.mark = ",", trim = TRUE)

dot <- paste0('
digraph participant_flow {
  graph [layout = dot, rankdir = TB, nodesep = 0.4, ranksep = 0.5]

  node [
    shape = box, style = "rounded,filled", fillcolor = "#F4F7FB",
    color = "#52677D", fontname = Arial, fontsize = 10,
    margin = "0.16,0.10"
  ]
  edge [color = "#52677D", arrowsize = 0.7]

  // Main-flow boxes (remaining participants)
  source  [label = "Base cohort\\nn = ', f(n_source), '"]
  s_cf    [label = "Cancer-free participants\\nn = ', f(n_cancer_free), '"]
  s_elig  [label = "Without night-shift work\\nn = ', f(n_eligible), '"]
  s_out   [label = "Complete BMI and diabetes data\\nn = ', f(n_after_bmi_diabetes), '"]
  indoor  [label = "Indoor ALAN population\\nAll regions\\nn = ', f(n_indoor), '"]
  outdoor [label = "Outdoor ALAN population\\nBarcelona and Madrid\\nn = ', f(n_outdoor), '"]
  in_fin  [label = "Indoor ALAN analysis sample\\nn = ', f(indoor_alan_available), '"]
  out_fin [label = "Outdoor ALAN analysis sample\\nn = ', f(outdoor_alan_available), '"]

  // Exclusion boxes
  node [fillcolor = "#FFFFFF", color = "#9AA5B1"]
  ex1    [label = "Cancer cases\\nn = ', f(n_cancer_cases_removed), '"]
  ex2    [label = "Current/past night workers\\nn = ', f(n_night_workers_removed), '"]
  ex3    [label = "BMI or type 2 diabetes missing\\nn = ', f(n_bmi_diabetes_removed), '\\n(BMI: ', f(n_bmi_removed), '; diabetes: ', f(n_diabetes_removed), ')"]
  ex_in  [label = "Indoor ALAN missing\\nn = ', f(indoor_alan_missing), '"]
  ex_out [label = "Outdoor ALAN missing\\nn = ', f(outdoor_alan_missing), '"]

  // Invisible junction points where exclusion arrows branch off
  node [shape = point, width = 0, height = 0, label = "", style = invis]
  j1; j2; j3; j_in; j_out

  // Keep final-step junctions in the same column as their boxes
  indoor  [group = g_in];  j_in  [group = g_in];  in_fin  [group = g_in]
  outdoor [group = g_out]; j_out [group = g_out]; out_fin [group = g_out]

  // Main flow
  source -> j1 [arrowhead = none]
  j1 -> s_cf
  s_cf -> j2 [arrowhead = none]
  j2 -> s_elig
  s_elig -> j3 [arrowhead = none]
  j3 -> s_out

  s_out -> indoor
  s_out -> outdoor

  indoor -> j_in [arrowhead = none]
  j_in -> in_fin
  outdoor -> j_out [arrowhead = none]
  j_out -> out_fin

  // Exclusion arrows for the shared steps
  { rank = same; j1; ex1 }
  { rank = same; j2; ex2 }
  { rank = same; j3; ex3 }
  j1 -> ex1
  j2 -> ex2
  j3 -> ex3

  // Final step: exclusion boxes to the right of their arrows
  { rank = same; indoor; outdoor }
  { rank = same; j_in; ex_in; j_out; ex_out }
  j_in -> ex_in
  ex_in -> j_out [style = invis]
  j_out -> ex_out
}
')

flow <- DiagrammeR::grViz(dot)
flow

# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

dir.create("output", showWarnings = FALSE, recursive = TRUE)

htmlwidgets::saveWidget(flow, "output/participant_flow.html", selfcontained = TRUE)

# PNG via DiagrammeRsvg/rsvg, if installed
if (requireNamespace("DiagrammeRsvg", quietly = TRUE) &&
    requireNamespace("rsvg", quietly = TRUE)) {
  svg <- DiagrammeRsvg::export_svg(flow)
  rsvg::rsvg_png(charToRaw(svg), "output/participant_flow.png", width = 2400)
}

# Optional: render with system Graphviz (if installed), which gave the
# straight-arrow layout in my test
if (nzchar(Sys.which("dot"))) {
  writeLines(dot, "output/participant_flow.dot")
  system2("dot", c("-Tpng", "-Gdpi=300",
                   "output/participant_flow.dot",
                   "-o", "output/participant_flow_graphviz.png"))
}