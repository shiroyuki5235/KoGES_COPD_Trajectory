###############################################################################
# KoGES PRISm-COPD trajectory analysis
# Script 03. Make article-style figures and run manifests
# Version: 1.0.0
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
})

cat("\n[", as.character(Sys.time()), "] Script 03 started.\n", sep = "")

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
out_dir <- file.path(output_root, "3_figures_and_manifests")
figure_dir <- file.path(out_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_root, "session_info"), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(script01_output)) {
  stop("trajectory_analysis_data_private.rds was not found. Run R/01_prepare_spirometric_trajectories.R first.")
}

analysis_object <- readRDS(script01_output)
cohort_wide <- analysis_object$cohort_wide_private
spiro_long <- analysis_object$spirometry_long_private
flow_summary <- analysis_object$flow_summary

cohort_wide$Trajectory_group <- factor(as.character(cohort_wide$Trajectory_group), levels = c("NN", "NP", "NC"))
spiro_long$Spirometry_class <- factor(as.character(spiro_long$Spirometry_class), levels = c("Normal", "PRISm", "COPD"))
spiro_long$Trajectory_group <- factor(as.character(cohort_wide$Trajectory_group[match(spiro_long$DIST_ID, cohort_wide$DIST_ID)]), levels = c("NN", "NP", "NC"))

# =============================================================================
# Module 01. Plot helper
# =============================================================================

save_plot_dual <- function(filename_base, plot_function, width_in, height_in, png_dpi = 1200) {
  pdf(file.path(figure_dir, paste0(filename_base, ".pdf")), width = width_in, height = height_in, useDingbats = FALSE)
  plot_function()
  dev.off()
  png(file.path(figure_dir, paste0(filename_base, "_", png_dpi, "dpi.png")),
      width = width_in, height = height_in, units = "in", res = png_dpi,
      type = if (capabilities("cairo")) "cairo-png" else "Xlib")
  plot_function()
  dev.off()
}

format_panel_title <- function(x) {
  if (x == "NN") return("Normal to Normal")
  if (x == "NP") return("Normal to PRISm")
  if (x == "NC") return("Normal to COPD")
  x
}

# =============================================================================
# Module 02. Figure source data export
# =============================================================================

figure2_source <- cohort_wide[, c(
  "DIST_ID", "Trajectory_group",
  paste0("FEV1_percent_predicted_", 1:7),
  paste0("FEV1_FVC_ratio_", 1:7),
  paste0("Class_", 1:7)
), drop = FALSE]
figure2_source$DIST_ID <- paste0("participant_", seq_len(nrow(figure2_source)))
write.table(figure2_source, file.path(out_dir, "figure2_trajectory_source_redacted_ids.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

figure3_source <- spiro_long[, c("Wave", "Examination", "FEV1_percent_predicted", "FEV1_FVC_ratio", "Spirometry_class"), drop = FALSE]
write.table(figure3_source, file.path(out_dir, "figure3_population_distribution_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(flow_summary, file.path(out_dir, "figure1_flow_counts_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# Module 03. Figure 2: individual-level longitudinal trajectories
# =============================================================================

plot_spaghetti_panel <- function(df, value_prefix, ylim, ylab, main_title, threshold) {
  waves <- 1:7
  cols <- paste0(value_prefix, "_", waves)
  plot(waves, rep(NA_real_, length(waves)), type = "n", ylim = ylim,
       xlab = "Time (1-7)", ylab = ylab, main = main_title, xaxt = "n")
  axis(1, at = waves, labels = waves)
  abline(h = threshold, lty = 3, lwd = 2, col = "grey35")
  if (nrow(df) == 0) {
    text(4, mean(ylim), "No participants")
    return(invisible(NULL))
  }
  mat <- as.matrix(df[, cols, drop = FALSE])
  line_col <- grDevices::rainbow(nrow(mat), alpha = 0.8)
  for (i in seq_len(nrow(mat))) {
    lines(waves, mat[i, ], lwd = 1.4, col = line_col[i])
  }
}

plot_figure2_trajectories <- function() {
  np <- cohort_wide[cohort_wide$Trajectory_group == "NP", , drop = FALSE]
  nc <- cohort_wide[cohort_wide$Trajectory_group == "NC", , drop = FALSE]
  layout(matrix(c(1, 1, 2, 3, 4, 4, 5, 6), nrow = 4, byrow = TRUE), heights = c(0.2, 1, 0.2, 1))
  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(0.5, 0.5, expression(paste("FEV"[1], " (% predicted) trajectories")), cex = 1.3, font = 2)
  par(mar = c(4.5, 4.5, 2.5, 1))
  plot_spaghetti_panel(np, "FEV1_percent_predicted", c(40, 200), expression(paste("FEV"[1], " (% predicted)")), "Normal to PRISm", 80)
  plot_spaghetti_panel(nc, "FEV1_percent_predicted", c(40, 200), expression(paste("FEV"[1], " (% predicted)")), "Normal to COPD", 80)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(0.5, 0.5, expression(paste("FEV"[1], "/FVC (%) trajectories")), cex = 1.3, font = 2)
  par(mar = c(4.5, 4.5, 2.5, 1))
  plot_spaghetti_panel(np, "FEV1_FVC_ratio", c(65, 80), expression(paste("FEV"[1], "/FVC (%)")), "Normal to PRISm", 70)
  plot_spaghetti_panel(nc, "FEV1_FVC_ratio", c(65, 80), expression(paste("FEV"[1], "/FVC (%)")), "Normal to COPD", 70)
  layout(1)
}

save_plot_dual("Figure2_individual_longitudinal_trajectories", plot_figure2_trajectories, width_in = 8, height_in = 9, png_dpi = 1200)

# =============================================================================
# Module 04. Figure 3: population distribution across seven examinations
# =============================================================================

scatter_panel <- function(df, wave_id, panel_title) {
  sub <- df[df$Wave == wave_id, , drop = FALSE]
  plot(sub$FEV1_percent_predicted, sub$FEV1_FVC_ratio,
       pch = 16, cex = 0.65, col = "black",
       xlab = expression(paste("FEV"[1], " (% predicted)")),
       ylab = expression(paste("FEV"[1], "/FVC (%)")),
       main = panel_title,
       ylim = c(65, 80))
  idx_prism <- which(sub$Spirometry_class == "PRISm")
  if (length(idx_prism) > 0) points(sub$FEV1_percent_predicted[idx_prism], sub$FEV1_FVC_ratio[idx_prism], pch = 16, cex = 0.75, col = "#E868A2")
  idx_copd <- which(sub$Spirometry_class == "COPD")
  if (length(idx_copd) > 0) points(sub$FEV1_percent_predicted[idx_copd], sub$FEV1_FVC_ratio[idx_copd], pch = 16, cex = 0.75, col = "#007AAE")
  abline(h = 70, lty = 3, lwd = 2, col = "grey35")
  abline(v = 80, lty = 3, lwd = 2, col = "#459BA8")
}

plot_figure3_scatter <- function() {
  par(mfrow = c(2, 4), mar = c(4.3, 4.3, 2.5, 1))
  panel_titles <- c("Baseline", paste0("Examination ", 2:7))
  for (w in 1:7) scatter_panel(spiro_long, w, panel_titles[w])
  plot.new()
  legend("center", legend = c("Normal", "PRISm", "COPD", "FEV1/FVC 70%", "FEV1 80% predicted"),
         pch = c(16, 16, 16, NA, NA), lty = c(NA, NA, NA, 3, 3),
         col = c("black", "#E868A2", "#007AAE", "grey35", "#459BA8"), bty = "n", cex = 0.9)
}

save_plot_dual("Figure3_population_distribution_across_examinations", plot_figure3_scatter, width_in = 12, height_in = 6.5, png_dpi = 1200)

# =============================================================================
# Module 05. Generated-output manifest
# =============================================================================

files <- list.files(output_root, recursive = TRUE, full.names = TRUE, all.files = FALSE)
files <- files[file.info(files)$isdir == FALSE]
manifest <- data.frame(
  relative_path = sub(paste0("^", normalizePath(output_root, winslash = "/", mustWork = FALSE), "/?"), "", normalizePath(files, winslash = "/", mustWork = FALSE)),
  size_bytes = file.info(files)$size,
  stringsAsFactors = FALSE
)
write.table(manifest, file.path(out_dir, "generated_output_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(capture.output(sessionInfo()), con = file.path(output_root, "session_info", "session_info_script03.txt"))
cat("[Completed] Script 03 outputs written under: ", out_dir, "\n", sep = "")
