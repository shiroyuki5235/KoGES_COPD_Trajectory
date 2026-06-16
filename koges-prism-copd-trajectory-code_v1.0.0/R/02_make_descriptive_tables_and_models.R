###############################################################################
# KoGES PRISm-COPD trajectory analysis
# Script 02. Make descriptive tables and multivariable logistic models
# Version: 1.0.0
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
})

cat("\n[", as.character(Sys.time()), "] Script 02 started.\n", sep = "")

# =============================================================================
# Module 00. Runtime configuration
# =============================================================================

get_env_or_default <- function(name, default_value) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || !nzchar(value)) return(default_value)
  value
}

project_root <- normalizePath(get_env_or_default("KOGES_PROJECT_ROOT", getwd()), mustWork = FALSE)
output_root <- normalizePath(get_env_or_default("KOGES_OUTPUT_DIR", file.path(project_root, "results", "koges_prism_copd_trajectory_v1_0_0")), mustWork = FALSE)
script01_output <- file.path(output_root, "trajectory_analysis_data_private.rds")
out_dir <- file.path(output_root, "2_descriptive_tables_and_models")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_root, "session_info"), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(script01_output)) {
  stop("trajectory_analysis_data_private.rds was not found. Run R/01_prepare_spirometric_trajectories.R first.")
}

analysis_object <- readRDS(script01_output)
baseline <- analysis_object$baseline_covariates_private
cohort_wide <- analysis_object$cohort_wide_private

baseline$Trajectory_group <- factor(as.character(baseline$Trajectory_group), levels = c("NN", "NP", "NC"))

# =============================================================================
# Module 01. Helper routines for manuscript-oriented tables
# =============================================================================

mean_sd_text <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  n <- sum(!is.na(x))
  if (n == 0) return(NA_character_)
  paste0(round(mean(x, na.rm = TRUE), 2), "±", round(sd(x, na.rm = TRUE), 2))
}

n_pct_text <- function(x, level = 1) {
  x <- suppressWarnings(as.integer(x))
  denom <- sum(!is.na(x))
  if (denom == 0) return(NA_character_)
  n <- sum(x == level, na.rm = TRUE)
  paste0(n, " (", round(n / denom * 100, 1), "%)")
}

kruskal_p <- function(x, g) {
  tmp <- data.frame(x = suppressWarnings(as.numeric(x)), g = g)
  tmp <- tmp[!is.na(tmp$x) & !is.na(tmp$g), , drop = FALSE]
  if (nrow(tmp) < 3 || length(unique(tmp$g)) < 2) return(NA_real_)
  out <- try(kruskal.test(x ~ g, data = tmp)$p.value, silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  as.numeric(out)
}

fisher_p <- function(x, g) {
  tmp <- data.frame(x = x, g = g)
  tmp <- tmp[!is.na(tmp$x) & !is.na(tmp$g), , drop = FALSE]
  if (nrow(tmp) < 3 || length(unique(tmp$g)) < 2 || length(unique(tmp$x)) < 2) return(NA_real_)
  tbl <- table(tmp$g, tmp$x)
  out <- try(fisher.test(tbl, simulate.p.value = TRUE, B = 20000)$p.value, silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  as.numeric(out)
}

pairwise_numeric_p <- function(x, g, group1, group2) {
  idx <- g %in% c(group1, group2) & !is.na(x) & !is.na(g)
  if (sum(idx) < 3) return(NA_real_)
  xx <- suppressWarnings(as.numeric(x[idx]))
  gg <- droplevels(factor(g[idx]))
  if (length(unique(gg)) < 2 || any(table(gg) < 2)) return(NA_real_)
  out <- try(wilcox.test(xx ~ gg, exact = FALSE)$p.value, silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  as.numeric(out)
}

pairwise_binary_p <- function(x, g, group1, group2) {
  idx <- g %in% c(group1, group2) & !is.na(x) & !is.na(g)
  if (sum(idx) < 3) return(NA_real_)
  xx <- x[idx]
  gg <- droplevels(factor(g[idx]))
  if (length(unique(gg)) < 2 || length(unique(xx)) < 2) return(NA_real_)
  out <- try(fisher.test(table(gg, xx))$p.value, silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  as.numeric(out)
}

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  as.character(signif(p, 3))
}

# =============================================================================
# Module 02. Table 3-style baseline characteristics
# =============================================================================

continuous_variables <- data.frame(
  Section = c(
    rep("Anthropometric and metabolic measures", 4),
    rep("Metabolic measures", 7),
    rep("Blood pressure", 2),
    rep("Lifestyle factors", 1),
    rep("Pulmonary function", 2)
  ),
  Variable = c(
    "Body mass index (kg/m2)",
    "Waist circumference (cm)",
    "Hip circumference (cm)",
    "Waist-to-hip ratio",
    "Fasting glucose, mg/dL",
    "1-hour glucose (OGTT), mg/dL",
    "2-hour glucose (OGTT), mg/dL",
    "Triglyceride, mg/dL",
    "HDL-cholesterol, mg/dL",
    "Aspartate aminotransferase (AST, U/L)",
    "Alanine aminotransferase (ALT, U/L)",
    "Systolic blood pressure (mmHg)",
    "Diastolic blood pressure (mmHg)",
    "Smoking exposure (pack-years)",
    "FEV1 (% predicted)",
    "FEV1/FVC (%)"
  ),
  Column = c(
    "bmi", "waist_circumference", "hip_circumference", "waist_to_hip_ratio",
    "fasting_glucose", "glucose_1h_ogtt", "glucose_2h_ogtt", "triglyceride", "hdl_cholesterol", "ast", "alt",
    "systolic_bp", "diastolic_bp", "pack_years", "FEV1_percent_predicted_baseline", "FEV1_FVC_ratio_baseline"
  ),
  stringsAsFactors = FALSE
)

binary_variables <- data.frame(
  Section = c(
    rep("Chronic diseases", 3),
    rep("Respiratory symptoms", 4),
    rep("Lifestyle factors", 2)
  ),
  Variable = c(
    "Hypertension, n (%)",
    "Cardiovascular disease, n (%)",
    "Diabetes mellitus, n (%)",
    "Chronic cough, n (%)",
    "Morning sputum production, n (%)",
    "Wheezing-related symptoms, n (%)",
    "Prolonged wheezing after exertion, n (%)",
    "Current drinker, n (%)",
    "Current smoker, n (%)"
  ),
  Column = c(
    "hypertension_binary", "cardiovascular_disease_binary", "diabetes_mellitus_binary",
    "chronic_cough_binary", "morning_sputum_binary", "wheeze_related_symptoms_binary", "prolonged_wheeze_after_exertion_binary",
    "current_drinker", "current_smoker"
  ),
  stringsAsFactors = FALSE
)

age_rows <- data.frame(
  Section = "Age group",
  Variable = c("Age <60 years", "Age >=60 years"),
  NN = c(
    n_pct_text(ifelse(baseline$age_group_60 == "<60 years", 1L, ifelse(is.na(baseline$age_group_60), NA_integer_, 0L))[baseline$Trajectory_group == "NN"]),
    n_pct_text(ifelse(baseline$age_group_60 == ">=60 years", 1L, ifelse(is.na(baseline$age_group_60), NA_integer_, 0L))[baseline$Trajectory_group == "NN"])
  ),
  NP = c(
    n_pct_text(ifelse(baseline$age_group_60 == "<60 years", 1L, ifelse(is.na(baseline$age_group_60), NA_integer_, 0L))[baseline$Trajectory_group == "NP"]),
    n_pct_text(ifelse(baseline$age_group_60 == ">=60 years", 1L, ifelse(is.na(baseline$age_group_60), NA_integer_, 0L))[baseline$Trajectory_group == "NP"])
  ),
  NC = c(
    n_pct_text(ifelse(baseline$age_group_60 == "<60 years", 1L, ifelse(is.na(baseline$age_group_60), NA_integer_, 0L))[baseline$Trajectory_group == "NC"]),
    n_pct_text(ifelse(baseline$age_group_60 == ">=60 years", 1L, ifelse(is.na(baseline$age_group_60), NA_integer_, 0L))[baseline$Trajectory_group == "NC"])
  ),
  Overall_P = NA_character_,
  NN_vs_NP_BH = NA_character_,
  NN_vs_NC_BH = NA_character_,
  NP_vs_NC_BH = NA_character_,
  stringsAsFactors = FALSE
)

continuous_rows <- list()
for (i in seq_len(nrow(continuous_variables))) {
  col <- continuous_variables$Column[i]
  x <- baseline[[col]]
  g <- baseline$Trajectory_group
  p_overall <- kruskal_p(x, g)
  p_pair <- c(
    NN_vs_NP = pairwise_numeric_p(x, g, "NN", "NP"),
    NN_vs_NC = pairwise_numeric_p(x, g, "NN", "NC"),
    NP_vs_NC = pairwise_numeric_p(x, g, "NP", "NC")
  )
  p_pair_adj <- p.adjust(p_pair, method = "BH")
  continuous_rows[[i]] <- data.frame(
    Section = continuous_variables$Section[i],
    Variable = continuous_variables$Variable[i],
    NN = mean_sd_text(x[g == "NN"]),
    NP = mean_sd_text(x[g == "NP"]),
    NC = mean_sd_text(x[g == "NC"]),
    Overall_P = format_p(p_overall),
    NN_vs_NP_BH = format_p(p_pair_adj["NN_vs_NP"]),
    NN_vs_NC_BH = format_p(p_pair_adj["NN_vs_NC"]),
    NP_vs_NC_BH = format_p(p_pair_adj["NP_vs_NC"]),
    stringsAsFactors = FALSE
  )
}
continuous_table <- data.table::rbindlist(continuous_rows, use.names = TRUE, fill = TRUE)

binary_rows <- list()
for (i in seq_len(nrow(binary_variables))) {
  col <- binary_variables$Column[i]
  x <- baseline[[col]]
  g <- baseline$Trajectory_group
  p_overall <- fisher_p(x, g)
  p_pair <- c(
    NN_vs_NP = pairwise_binary_p(x, g, "NN", "NP"),
    NN_vs_NC = pairwise_binary_p(x, g, "NN", "NC"),
    NP_vs_NC = pairwise_binary_p(x, g, "NP", "NC")
  )
  p_pair_adj <- p.adjust(p_pair, method = "BH")
  binary_rows[[i]] <- data.frame(
    Section = binary_variables$Section[i],
    Variable = binary_variables$Variable[i],
    NN = n_pct_text(x[g == "NN"]),
    NP = n_pct_text(x[g == "NP"]),
    NC = n_pct_text(x[g == "NC"]),
    Overall_P = format_p(p_overall),
    NN_vs_NP_BH = format_p(p_pair_adj["NN_vs_NP"]),
    NN_vs_NC_BH = format_p(p_pair_adj["NN_vs_NC"]),
    NP_vs_NC_BH = format_p(p_pair_adj["NP_vs_NC"]),
    stringsAsFactors = FALSE
  )
}
binary_table <- data.table::rbindlist(binary_rows, use.names = TRUE, fill = TRUE)

baseline_table <- data.table::rbindlist(list(age_rows, continuous_table, binary_table), use.names = TRUE, fill = TRUE)
write.table(baseline_table, file.path(out_dir, "table3_baseline_characteristics_by_trajectory.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# Module 03. Table 4-style multivariable logistic regression: NC vs NN
# =============================================================================

model_data <- baseline[baseline$Trajectory_group %in% c("NN", "NC"), , drop = FALSE]
model_data$NC_outcome <- ifelse(model_data$Trajectory_group == "NC", 1L, 0L)
model_data$current_smoker <- as.integer(model_data$current_smoker)
model_data$triglyceride_per_10 <- model_data$triglyceride / 10

candidate_predictors <- c(
  "age", "current_smoker", "waist_circumference", "systolic_bp",
  "fasting_glucose", "triglyceride_per_10", "hdl_cholesterol"
)

available_predictors <- candidate_predictors[candidate_predictors %in% names(model_data)]
keep_predictors <- available_predictors[sapply(available_predictors, function(v) sum(!is.na(model_data[[v]])) >= 10 && length(unique(model_data[[v]][!is.na(model_data[[v]])])) >= 2)]

logistic_results <- data.frame(
  Variable = character(),
  OR_95CI = character(),
  P_value = character(),
  N_model = integer(),
  Note = character(),
  stringsAsFactors = FALSE
)

if (length(keep_predictors) >= 2 && length(unique(model_data$NC_outcome)) == 2) {
  formula_text <- paste("NC_outcome ~", paste(keep_predictors, collapse = " + "))
  model_frame <- model_data[, c("NC_outcome", keep_predictors), drop = FALSE]
  model_frame <- model_frame[stats::complete.cases(model_frame), , drop = FALSE]
  if (nrow(model_frame) >= 30 && length(unique(model_frame$NC_outcome)) == 2) {
    fit <- glm(as.formula(formula_text), data = model_frame, family = binomial())
    co <- summary(fit)$coefficients
    ci <- suppressMessages(confint.default(fit))
    terms <- rownames(co)[rownames(co) != "(Intercept)"]
    for (term in terms) {
      or <- exp(co[term, "Estimate"])
      lo <- exp(ci[term, 1])
      hi <- exp(ci[term, 2])
      p <- co[term, "Pr(>|z|)"]
      logistic_results <- rbind(logistic_results, data.frame(
        Variable = term,
        OR_95CI = paste0(round(or, 2), " (", round(lo, 2), "-", round(hi, 2), ")"),
        P_value = format_p(p),
        N_model = nrow(model_frame),
        Note = "Multivariable logistic regression comparing NC with NN",
        stringsAsFactors = FALSE
      ))
    }
  } else {
    logistic_results <- data.frame(
      Variable = "model_not_fitted",
      OR_95CI = NA_character_,
      P_value = NA_character_,
      N_model = nrow(model_frame),
      Note = "Insufficient complete cases or outcome variation after complete-case filtering.",
      stringsAsFactors = FALSE
    )
  }
} else {
  logistic_results <- data.frame(
    Variable = "model_not_fitted",
    OR_95CI = NA_character_,
    P_value = NA_character_,
    N_model = nrow(model_data),
    Note = "Insufficient predictors or outcome variation.",
    stringsAsFactors = FALSE
  )
}

write.table(logistic_results, file.path(out_dir, "table4_multivariable_logistic_regression_NC_vs_NN.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# Module 04. Aggregate counts and optional workbook
# =============================================================================

summary_counts <- analysis_object$trajectory_distribution
write.table(summary_counts, file.path(out_dir, "trajectory_group_distribution_reexport.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Flow_counts")
  openxlsx::writeData(wb, "Flow_counts", analysis_object$flow_summary)
  openxlsx::addWorksheet(wb, "Trajectory_distribution")
  openxlsx::writeData(wb, "Trajectory_distribution", analysis_object$trajectory_distribution)
  openxlsx::addWorksheet(wb, "Baseline_characteristics")
  openxlsx::writeData(wb, "Baseline_characteristics", baseline_table)
  openxlsx::addWorksheet(wb, "Logistic_NC_vs_NN")
  openxlsx::writeData(wb, "Logistic_NC_vs_NN", logistic_results)
  openxlsx::saveWorkbook(wb, file.path(out_dir, "KoGES_PRISm_COPD_trajectory_tables_v1_0_0.xlsx"), overwrite = TRUE)
}

writeLines(capture.output(sessionInfo()), con = file.path(output_root, "session_info", "session_info_script02.txt"))
cat("[Completed] Script 02 outputs written under: ", out_dir, "\n", sep = "")
