###############################################################################
# KoGES PRISm-COPD trajectory analysis
# Script 01. Prepare spirometry classes and rule-based target trajectories
# Version: 1.0.0
#
# Purpose
#   1) Read processed KoGES Ansan-Ansung phenotype/spirometry input.
#   2) Classify each AS01-AS07 examination as Normal, PRISm, or COPD.
#   3) Construct clinically interpretable rule-based longitudinal trajectories.
#   4) Export aggregate cohort summaries and private local analysis objects.
#
# Public release note
#   This script is path-anonymized. It does not contain local user paths,
#   network paths, raw KoGES data, participant identifiers, or credentials.
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
})

cat("\n[", as.character(Sys.time()), "] Script 01 started.\n", sep = "")

# =============================================================================
# Module 00. Runtime configuration
# =============================================================================

get_env_or_default <- function(name, default_value) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || !nzchar(value)) return(default_value)
  value
}

as_logical_env <- function(name, default_value) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || !nzchar(value)) return(default_value)
  tolower(value) %in% c("true", "t", "1", "yes", "y")
}

project_root <- normalizePath(get_env_or_default("KOGES_PROJECT_ROOT", getwd()), mustWork = FALSE)
data_dir <- normalizePath(get_env_or_default("KOGES_DATA_DIR", file.path(project_root, "data")), mustWork = FALSE)
output_root <- normalizePath(get_env_or_default("KOGES_OUTPUT_DIR", file.path(project_root, "results", "koges_prism_copd_trajectory_v1_0_0")), mustWork = FALSE)
raw_file <- normalizePath(get_env_or_default("KOGES_RAW_FILE", file.path(data_dir, "ASAS01to10_Processed.txt.gz")), mustWork = FALSE)

require_medication_free <- as_logical_env("KOGES_REQUIRE_MEDICATION_FREE", TRUE)
write_private_intermediate <- as_logical_env("KOGES_WRITE_PRIVATE_INTERMEDIATE", TRUE)

out_dir <- file.path(output_root, "1_prepare_spirometric_trajectories")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "private"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "aggregate"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_root, "session_info"), recursive = TRUE, showWarnings = FALSE)

config <- data.frame(
  Parameter = c(
    "project_root", "data_dir", "output_root", "raw_file",
    "require_medication_free", "write_private_intermediate",
    "fev1_percent_predicted_cutoff", "fev1_fvc_ratio_cutoff", "invalid_value_ge"
  ),
  Value = c(
    "[local path redacted]", "[local path redacted]", "[local path redacted]", "[local path redacted]",
    as.character(require_medication_free), as.character(write_private_intermediate),
    "80", "70", "66666"
  ),
  stringsAsFactors = FALSE
)

write.table(config, file.path(out_dir, "aggregate", "run_parameters_redacted.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (!file.exists(raw_file)) {
  stop("Input file was not found. Set KOGES_RAW_FILE or place ASAS01to10_Processed.txt.gz in data/.")
}

# =============================================================================
# Module 01. Constants and helper routines
# =============================================================================

waves <- 1:7
exam_labels <- c("Baseline", paste0("Examination ", 2:7))
cut_fevpp <- 80
cut_fev1fvc <- 70
invalid_ge <- 66666
sentinel_na <- c(77777, 99999, 66666)
trajectory_levels <- c("NN", "NP", "NC")
trajectory_labels <- c(
  NN = "Normal maintainers",
  NP = "PRISm trajectory group",
  NC = "COPD trajectory group"
)

clean_numeric <- function(x) {
  out <- suppressWarnings(as.numeric(as.character(x)))
  out[out %in% sentinel_na] <- NA_real_
  out
}

clean_character <- function(x) {
  out <- as.character(x)
  out[out %in% as.character(sentinel_na)] <- NA_character_
  out
}

pick_first_existing <- function(candidate_names, available_names) {
  hit <- candidate_names[candidate_names %in% available_names]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

row_mean_available <- function(df, candidate_names) {
  cols <- candidate_names[candidate_names %in% names(df)]
  if (length(cols) == 0) return(rep(NA_real_, nrow(df)))
  mat <- as.matrix(data.frame(lapply(df[, cols, drop = FALSE], clean_numeric), check.names = FALSE))
  ans <- rowMeans(mat, na.rm = TRUE)
  ans[is.nan(ans)] <- NA_real_
  ans
}

classify_spirometry <- function(fevpp, ratio) {
  cls <- rep(NA_character_, length(fevpp))
  cls[!is.na(ratio) & ratio < cut_fev1fvc] <- "COPD"
  cls[is.na(cls) & !is.na(fevpp) & !is.na(ratio) & fevpp < cut_fevpp & ratio >= cut_fev1fvc] <- "PRISm"
  cls[is.na(cls) & !is.na(fevpp) & !is.na(ratio) & fevpp >= cut_fevpp & ratio >= cut_fev1fvc] <- "Normal"
  factor(cls, levels = c("Normal", "PRISm", "COPD"))
}

assign_target_trajectory <- function(class_vector) {
  x <- as.character(class_vector)
  if (any(is.na(x))) return(NA_character_)
  if (x[1] != "Normal") return(NA_character_)
  if (all(x == "Normal")) return("NN")
  if (x[7] == "PRISm") {
    first_prism <- which(x == "PRISm")[1]
    if (first_prism > 1 && all(x[1:(first_prism - 1)] == "Normal") && all(x[first_prism:7] == "PRISm")) {
      return("NP")
    }
    return(NA_character_)
  }
  if (x[7] == "COPD") {
    first_copd <- which(x == "COPD")[1]
    if (first_copd > 1 && all(x[1:(first_copd - 1)] %in% c("Normal", "PRISm")) && all(x[first_copd:7] == "COPD")) {
      return("NC")
    }
    return(NA_character_)
  }
  NA_character_
}

safe_table <- function(x) {
  tb <- table(x, useNA = "ifany")
  data.frame(Level = names(tb), N = as.integer(tb), stringsAsFactors = FALSE)
}

# =============================================================================
# Module 02. Load processed KoGES input
# =============================================================================

raw_dt <- data.table::fread(raw_file, sep = "\t", data.table = FALSE, showProgress = TRUE)
if (!"DIST_ID" %in% names(raw_dt)) {
  stop("DIST_ID column was not found in the input file.")
}

raw_dt$DIST_ID <- as.character(raw_dt$DIST_ID)
if (anyDuplicated(raw_dt$DIST_ID) > 0) {
  stop("DIST_ID contains duplicate values. Please inspect the processed KoGES input.")
}

rownames(raw_dt) <- raw_dt$DIST_ID
input_n <- nrow(raw_dt)
cat("[Input rows] ", input_n, "\n", sep = "")

# =============================================================================
# Module 03. Extract and classify AS01-AS07 spirometry
# =============================================================================

spirometry_wave_map <- data.frame(
  Wave = waves,
  Examination = exam_labels,
  FEV1_percent_predicted_column = c("AS01_SPFEVPP", "AS02_SPFEVPP", "AS03_SPFEVPP", "AS04_SP1_3", "AS05_SP1_3", "AS06_SP1_3", "AS07_SP1_3"),
  FEV1_percent_predicted_fallback = c(NA, NA, NA, "AS04_SP2_3", "AS05_SP2_3", "AS06_SP2_3", "AS07_SP2_3"),
  FEV1_FVC_ratio_column = c("AS01_SPFEV_FVCP", "AS02_SPFEV_FVCP", "AS03_SPFEV_FVCP", "AS04_SP3_1", "AS05_SP3_1", "AS06_SP3_1", "AS07_SP3_1"),
  stringsAsFactors = FALSE
)
write.table(spirometry_wave_map, file.path(out_dir, "aggregate", "spirometry_wave_variable_map.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

spiro_list <- vector("list", length(waves))
flow_rows <- list()
flow_index <- 1

for (w in waves) {
  pref <- sprintf("AS%02d_", w)
  fevpp_candidates <- c(
    spirometry_wave_map$FEV1_percent_predicted_column[w],
    spirometry_wave_map$FEV1_percent_predicted_fallback[w]
  )
  fevpp_col <- pick_first_existing(fevpp_candidates[!is.na(fevpp_candidates)], names(raw_dt))
  ratio_col <- pick_first_existing(spirometry_wave_map$FEV1_FVC_ratio_column[w], names(raw_dt))
  if (is.na(fevpp_col) || is.na(ratio_col)) {
    stop(paste0("Required spirometry columns were not found for wave ", w,
                ". Check spirometry_wave_variable_map.tsv and the KoGES variable dictionary."))
  }

  sp_cols <- grep(paste0("^", pref, "SP"), names(raw_dt), value = TRUE)
  if (length(sp_cols) == 0) sp_cols <- c(fevpp_col, ratio_col)
  sp_num <- as.data.frame(lapply(raw_dt[, sp_cols, drop = FALSE], clean_numeric), check.names = FALSE)
  row_has_any_spiro <- rowSums(!is.na(sp_num)) > 0
  row_extreme <- apply(sp_num, 1, function(z) any(!is.na(z) & z >= invalid_ge))
  row_after_qc <- row_has_any_spiro & !row_extreme

  fevpp <- clean_numeric(raw_dt[[fevpp_col]])
  ratio <- clean_numeric(raw_dt[[ratio_col]])
  fevpp[!row_after_qc] <- NA_real_
  ratio[!row_after_qc] <- NA_real_
  cls <- classify_spirometry(fevpp, ratio)

  spiro_list[[w]] <- data.frame(
    DIST_ID = raw_dt$DIST_ID,
    Wave = w,
    Examination = exam_labels[w],
    FEV1_percent_predicted = fevpp,
    FEV1_FVC_ratio = ratio,
    Spirometry_class = cls,
    Has_any_spirometry_record = row_has_any_spiro,
    Passed_extreme_value_QC = row_after_qc,
    stringsAsFactors = FALSE
  )

  flow_rows[[flow_index]] <- data.frame(
    Step = paste0("wave_", w, "_has_any_spirometry_record"),
    N = sum(row_has_any_spiro, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  flow_index <- flow_index + 1
  flow_rows[[flow_index]] <- data.frame(
    Step = paste0("wave_", w, "_passed_extreme_value_QC"),
    N = sum(row_after_qc, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  flow_index <- flow_index + 1
  flow_rows[[flow_index]] <- data.frame(
    Step = paste0("wave_", w, "_classifiable"),
    N = sum(!is.na(cls)),
    stringsAsFactors = FALSE
  )
  flow_index <- flow_index + 1
}

spiro_long_all <- data.table::rbindlist(spiro_list, use.names = TRUE, fill = TRUE)

# Build wide matrix for all seven waves.
spiro_wide <- data.frame(DIST_ID = raw_dt$DIST_ID, stringsAsFactors = FALSE)
for (w in waves) {
  tmp <- spiro_list[[w]][match(spiro_wide$DIST_ID, spiro_list[[w]]$DIST_ID), ]
  spiro_wide[[paste0("FEV1_percent_predicted_", w)]] <- tmp$FEV1_percent_predicted
  spiro_wide[[paste0("FEV1_FVC_ratio_", w)]] <- tmp$FEV1_FVC_ratio
  spiro_wide[[paste0("Class_", w)]] <- as.character(tmp$Spirometry_class)
  spiro_wide[[paste0("Passed_QC_", w)]] <- tmp$Passed_extreme_value_QC
  spiro_wide[[paste0("Has_record_", w)]] <- tmp$Has_any_spirometry_record
}

class_cols <- paste0("Class_", waves)
record_cols <- paste0("Has_record_", waves)
qc_cols <- paste0("Passed_QC_", waves)
spiro_wide$All_7_records_present_after_QC <- apply(spiro_wide[, qc_cols, drop = FALSE], 1, all)
spiro_wide$All_7_classifiable <- apply(!is.na(spiro_wide[, class_cols, drop = FALSE]), 1, all)
spiro_wide$Baseline_normal <- spiro_wide$Class_1 == "Normal"

# =============================================================================
# Module 04. Define rule-based target trajectories
# =============================================================================

trajectory <- apply(spiro_wide[, class_cols, drop = FALSE], 1, assign_target_trajectory)
spiro_wide$Trajectory_group <- factor(trajectory, levels = trajectory_levels)

spiro_wide$First_PRISm_wave <- apply(spiro_wide[, class_cols, drop = FALSE], 1, function(x) {
  idx <- which(as.character(x) == "PRISm")
  if (length(idx) == 0) return(NA_integer_)
  idx[1]
})
spiro_wide$First_COPD_wave <- apply(spiro_wide[, class_cols, drop = FALSE], 1, function(x) {
  idx <- which(as.character(x) == "COPD")
  if (length(idx) == 0) return(NA_integer_)
  idx[1]
})
spiro_wide$PRISm_before_COPD <- with(spiro_wide, !is.na(First_PRISm_wave) & !is.na(First_COPD_wave) & First_PRISm_wave < First_COPD_wave)

cohort_before_medication_filter <- spiro_wide[!is.na(spiro_wide$Trajectory_group), , drop = FALSE]

# =============================================================================
# Module 05. Baseline medication-free restriction
# =============================================================================

medication_status_note <- "Baseline medication-free filter was not applied."
cohort_final <- cohort_before_medication_filter

baseline_drug_col <- "AS01_DRUG"
if (require_medication_free) {
  if (!baseline_drug_col %in% names(raw_dt)) {
    warning("AS01_DRUG was not found. Medication-free restriction could not be applied.")
    medication_status_note <- "AS01_DRUG was not found; medication-free filter was not applied."
  } else {
    baseline_drug <- clean_character(raw_dt[[baseline_drug_col]])
    baseline_drug <- baseline_drug[match(cohort_before_medication_filter$DIST_ID, raw_dt$DIST_ID)]
    no_medication <- baseline_drug %in% c("0", "1")
    cohort_final <- cohort_before_medication_filter[no_medication, , drop = FALSE]
    medication_status_note <- "Medication-free filter applied using AS01_DRUG; values 0/1 were treated as no baseline >=3-month medication history."
  }
}

cohort_final$Trajectory_group <- factor(as.character(cohort_final$Trajectory_group), levels = trajectory_levels)

# =============================================================================
# Module 06. Build baseline covariate table for downstream analyses
# =============================================================================

candidate_map <- list(
  age = c("AS01_AGE", "AGE", "age"),
  sex = c("AS01_SEX", "SEX", "sex"),
  fasting_glucose = c("AS01_GLU0_TR", "AS01_GLU0", "GLU0_TR"),
  glucose_1h_ogtt = c("AS01_GLU60_TR", "AS01_GLU60", "GLU60_TR"),
  glucose_2h_ogtt = c("AS01_GLU120_TR", "AS01_GLU120", "GLU120_TR"),
  triglyceride = c("AS01_TG", "AS01_TRIG", "AS01_TCHL_TR", "TG", "TRIG"),
  hdl_cholesterol = c("AS01_HDL", "AS01_HDL_TR", "HDL"),
  ast = c("AS01_AST_TR", "AS01_AST", "AST_TR"),
  alt = c("AS01_ALT_TR", "AS01_ALT", "ALT_TR"),
  height = c("AS01_HEIGHT", "HEIGHT"),
  weight = c("AS01_WEIGHT", "WEIGHT"),
  systolic_bp_left = c("AS01_BPSIT1LS", "AS01_BPSITL", "BPSIT1LS"),
  systolic_bp_right = c("AS01_BPSIT1RS", "AS01_BPSITR", "BPSIT1RS"),
  diastolic_bp_left = c("AS01_BPSIT1LD", "BPSIT1LD"),
  diastolic_bp_right = c("AS01_BPSIT1RD", "BPSIT1RD"),
  hypertension = c("AS01_PDHT", "PDHT"),
  diabetes_mellitus = c("AS01_PDDM", "PDDM"),
  cardiovascular_disease = c("AS01_PDMI", "AS01_PDCH", "AS01_PDCD", "PDMI"),
  chronic_cough = c("AS01_CGH", "AS02_CGH", "AS02_CGHCNT"),
  morning_sputum = c("AS01_SPTMWK", "AS02_SPTMWK", "AS02_SPTMWNT"),
  wheeze_related_symptoms = c("AS01_BRHRDWK", "AS02_BRHRDWK", "AS02_BRTGHTWK"),
  prolonged_wheeze_after_exertion = c("AS01_BRSSCHRDW", "AS02_BRSSCHRDW"),
  current_drinker_raw = c("AS01_DRINK", "DRINK"),
  smoking_status_raw = c("AS01_SMOKEA", "AS01_SMOKE", "SMOKEA"),
  pack_years = c("AS01_PACKYR", "PACKYR")
)

baseline_cov <- data.frame(
  DIST_ID = cohort_final$DIST_ID,
  Trajectory_group = cohort_final$Trajectory_group,
  stringsAsFactors = FALSE
)

selected_columns <- data.frame(Variable = character(), Selected_column = character(), stringsAsFactors = FALSE)
for (nm in names(candidate_map)) {
  selected <- pick_first_existing(candidate_map[[nm]], names(raw_dt))
  selected_columns <- rbind(selected_columns, data.frame(Variable = nm, Selected_column = ifelse(is.na(selected), "[not found]", selected), stringsAsFactors = FALSE))
  if (is.na(selected)) {
    baseline_cov[[nm]] <- NA
  } else {
    baseline_cov[[nm]] <- raw_dt[cohort_final$DIST_ID, selected]
  }
}

write.table(selected_columns, file.path(out_dir, "aggregate", "baseline_covariate_column_map.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

numeric_vars <- c(
  "age", "fasting_glucose", "glucose_1h_ogtt", "glucose_2h_ogtt",
  "triglyceride", "hdl_cholesterol", "ast", "alt", "height", "weight",
  "systolic_bp_left", "systolic_bp_right", "diastolic_bp_left", "diastolic_bp_right",
  "pack_years"
)
for (v in numeric_vars) baseline_cov[[v]] <- clean_numeric(baseline_cov[[v]])

baseline_cov$waist_circumference <- row_mean_available(raw_dt[cohort_final$DIST_ID, , drop = FALSE], c("AS01_WAIST1", "AS01_WAIST2", "AS01_WAIST3"))
baseline_cov$hip_circumference <- row_mean_available(raw_dt[cohort_final$DIST_ID, , drop = FALSE], c("AS01_HIP1", "AS01_HIP2", "AS01_HIP3"))
baseline_cov$bmi <- baseline_cov$weight / ((baseline_cov$height / 100)^2)
baseline_cov$waist_to_hip_ratio <- baseline_cov$waist_circumference / baseline_cov$hip_circumference
baseline_cov$systolic_bp <- rowMeans(cbind(baseline_cov$systolic_bp_left, baseline_cov$systolic_bp_right), na.rm = TRUE)
baseline_cov$diastolic_bp <- rowMeans(cbind(baseline_cov$diastolic_bp_left, baseline_cov$diastolic_bp_right), na.rm = TRUE)
baseline_cov$systolic_bp[is.nan(baseline_cov$systolic_bp)] <- NA_real_
baseline_cov$diastolic_bp[is.nan(baseline_cov$diastolic_bp)] <- NA_real_

baseline_cov$age_group_60 <- ifelse(!is.na(baseline_cov$age) & baseline_cov$age >= 60, ">=60 years", "<60 years")
baseline_cov$age_group_60[is.na(baseline_cov$age)] <- NA_character_
baseline_cov$sex_label <- ifelse(as.character(baseline_cov$sex) %in% c("1", "M", "Male", "male"), "Male",
                                 ifelse(as.character(baseline_cov$sex) %in% c("2", "F", "Female", "female"), "Female", NA_character_))

for (v in c("hypertension", "diabetes_mellitus", "cardiovascular_disease", "chronic_cough", "morning_sputum", "wheeze_related_symptoms", "prolonged_wheeze_after_exertion")) {
  z <- clean_character(baseline_cov[[v]])
  baseline_cov[[paste0(v, "_binary")]] <- ifelse(z %in% c("2", "Yes", "yes", "Y", "1_yes"), 1L,
                                                  ifelse(z %in% c("0", "1", "No", "no", "N"), 0L, NA_integer_))
}

smoking_raw <- clean_character(baseline_cov$smoking_status_raw)
baseline_cov$current_smoker <- ifelse(smoking_raw %in% c("2", "3", "Current", "current"), 1L,
                                      ifelse(smoking_raw %in% c("0", "1", "Never", "Former", "never", "former"), 0L, NA_integer_))

drink_raw <- clean_character(baseline_cov$current_drinker_raw)
baseline_cov$current_drinker <- ifelse(drink_raw %in% c("2", "Yes", "yes", "Y", "Current", "current"), 1L,
                                       ifelse(drink_raw %in% c("0", "1", "No", "no", "N"), 0L, NA_integer_))

baseline_cov$FEV1_percent_predicted_baseline <- cohort_final$FEV1_percent_predicted_1
baseline_cov$FEV1_FVC_ratio_baseline <- cohort_final$FEV1_FVC_ratio_1

# =============================================================================
# Module 07. Aggregate article-aligned output tables
# =============================================================================

flow_summary <- rbind(
  data.frame(Step = "total_processed_input_records", N = input_n, stringsAsFactors = FALSE),
  data.frame(Step = "baseline_has_any_spirometry_record", N = sum(spiro_wide$Has_record_1, na.rm = TRUE), stringsAsFactors = FALSE),
  data.frame(Step = "baseline_passed_extreme_value_QC", N = sum(spiro_wide$Passed_QC_1, na.rm = TRUE), stringsAsFactors = FALSE),
  data.frame(Step = "baseline_classifiable", N = sum(!is.na(spiro_wide$Class_1)), stringsAsFactors = FALSE),
  data.frame(Step = "all_7_examinations_passed_QC", N = sum(spiro_wide$All_7_records_present_after_QC, na.rm = TRUE), stringsAsFactors = FALSE),
  data.frame(Step = "all_7_examinations_classifiable", N = sum(spiro_wide$All_7_classifiable, na.rm = TRUE), stringsAsFactors = FALSE),
  data.frame(Step = "baseline_normal_among_all_7_classifiable", N = sum(spiro_wide$All_7_classifiable & spiro_wide$Baseline_normal, na.rm = TRUE), stringsAsFactors = FALSE),
  data.frame(Step = "target_monotone_trajectories_before_medication_filter", N = nrow(cohort_before_medication_filter), stringsAsFactors = FALSE),
  data.frame(Step = "final_target_trajectory_cohort", N = nrow(cohort_final), stringsAsFactors = FALSE)
)

write.table(flow_summary, file.path(out_dir, "aggregate", "figure1_flow_counts_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

trajectory_distribution <- data.frame(
  Item = c("Normal maintainers", "PRISm trajectory group", "COPD trajectory group", "COPD without preceding PRISm", "PRISm before COPD"),
  N = c(
    sum(cohort_final$Trajectory_group == "NN", na.rm = TRUE),
    sum(cohort_final$Trajectory_group == "NP", na.rm = TRUE),
    sum(cohort_final$Trajectory_group == "NC", na.rm = TRUE),
    sum(cohort_final$Trajectory_group == "NC" & !cohort_final$PRISm_before_COPD, na.rm = TRUE),
    sum(cohort_final$Trajectory_group == "NC" & cohort_final$PRISm_before_COPD, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)
trajectory_distribution$Pct <- round(trajectory_distribution$N / nrow(cohort_final) * 100, 2)
write.table(trajectory_distribution, file.path(out_dir, "aggregate", "table1_distribution_of_spirometric_trajectory_groups.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

longitudinal_summary <- data.frame(
  Variable = character(),
  stringsAsFactors = FALSE
)
for (w in waves) {
  class_col <- paste0("Class_", w)
  fev_col <- paste0("FEV1_percent_predicted_", w)
  ratio_col <- paste0("FEV1_FVC_ratio_", w)
  tmp_values <- c(
    Participants = nrow(cohort_final),
    Normal = sum(cohort_final[[class_col]] == "Normal", na.rm = TRUE),
    PRISm = sum(cohort_final[[class_col]] == "PRISm", na.rm = TRUE),
    COPD = sum(cohort_final[[class_col]] == "COPD", na.rm = TRUE)
  )
  if (w == 1) {
    longitudinal_summary <- data.frame(
      Variable = c("Participants", "Class: Normal", "Class: PRISm", "Class: COPD", "FEV1 (%pred)", "FEV1/FVC (%)"),
      stringsAsFactors = FALSE
    )
  }
  longitudinal_summary[[exam_labels[w]]] <- c(
    as.character(tmp_values["Participants"]),
    as.character(tmp_values["Normal"]),
    as.character(tmp_values["PRISm"]),
    as.character(tmp_values["COPD"]),
    paste0(round(mean(cohort_final[[fev_col]], na.rm = TRUE), 2), "±", round(sd(cohort_final[[fev_col]], na.rm = TRUE), 2)),
    paste0(round(mean(cohort_final[[ratio_col]], na.rm = TRUE), 2), "±", round(sd(cohort_final[[ratio_col]], na.rm = TRUE), 2))
  )
}
write.table(longitudinal_summary, file.path(out_dir, "aggregate", "table2_longitudinal_summary_across_seven_examinations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

class_count_rows <- list()
idx <- 1
for (w in waves) {
  cls <- factor(cohort_final[[paste0("Class_", w)]], levels = c("Normal", "PRISm", "COPD"))
  tb <- table(cls)
  class_count_rows[[idx]] <- data.frame(
    Wave = w,
    Examination = exam_labels[w],
    Normal = as.integer(tb["Normal"]),
    PRISm = as.integer(tb["PRISm"]),
    COPD = as.integer(tb["COPD"]),
    stringsAsFactors = FALSE
  )
  idx <- idx + 1
}
class_counts_by_visit <- data.table::rbindlist(class_count_rows, use.names = TRUE, fill = TRUE)
write.table(class_counts_by_visit, file.path(out_dir, "aggregate", "class_counts_by_examination.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Redacted notes.
writeLines(c(
  "KoGES PRISm-COPD trajectory analysis v1.0.0",
  paste0("Medication restriction note: ", medication_status_note),
  "Individual-level intermediate files are written only to the local results/private folder and should not be committed to GitHub or Zenodo.",
  "The public repository is designed to release code and documentation only."
), con = file.path(out_dir, "aggregate", "analysis_notes.txt"))

# =============================================================================
# Module 08. Save private local intermediate for scripts 02-03
# =============================================================================

analysis_object <- list(
  config_redacted = config,
  flow_summary = flow_summary,
  trajectory_distribution = trajectory_distribution,
  class_counts_by_visit = class_counts_by_visit,
  cohort_wide_private = cohort_final,
  baseline_covariates_private = baseline_cov,
  spirometry_long_private = spiro_long_all[spiro_long_all$DIST_ID %in% cohort_final$DIST_ID, ],
  spirometry_wave_map = spirometry_wave_map,
  medication_status_note = medication_status_note
)

if (write_private_intermediate) {
  saveRDS(analysis_object, file.path(out_dir, "private", "trajectory_analysis_data_private.rds"))
  saveRDS(analysis_object, file.path(output_root, "trajectory_analysis_data_private.rds"))
}

writeLines(capture.output(sessionInfo()), con = file.path(output_root, "session_info", "session_info_script01.txt"))

cat("[Completed] Script 01 outputs written under: ", out_dir, "\n", sep = "")
