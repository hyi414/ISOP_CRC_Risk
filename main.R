################################################################################
# Main run file for MS-IsoP CRC Risk, International Journal of Cancer
#
# This script reproduces the accepted manuscript's main conditional logistic
# regression analyses and publication-quality line-art figures. Helper functions
# are stored in tools.R.
#
# Data note:
#   Participant-level analytic data are restricted and should not be committed to
#   GitHub. Place them in ./data or set ISOP_DATA_DIR.
#
# Required SWHS/SMHS inputs:
#   - SWMHS 1031.RData       # contains object df_pre1
#   - lsop in QCs.csv        # batch QC measurements
#
# Optional SCCS inputs:
#   - 1014.RData             # contains SCCS df_pre object, or normalize_SCCS.csv
#   - ID_batch.csv           # SCCS ID-to-batch map, required with 1014.RData
################################################################################

options(stringsAsFactors = FALSE)

cmd_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SCRIPT_DIR <- if (!is.na(cmd_file) && nzchar(cmd_file)) dirname(normalizePath(cmd_file)) else getwd()
source(file.path(SCRIPT_DIR, "tools.R"))

required_pkgs <- c(
  "rms", "Hmisc", "survival", "ggplot2", "dplyr", "readr", "patchwork", "tibble"
)
check_required_packages(required_pkgs)
load_required_packages()

PROJECT_DIR <- normalizePath(Sys.getenv("ISOP_PROJECT_DIR", SCRIPT_DIR), mustWork = FALSE)
DATA_DIR <- Sys.getenv("ISOP_DATA_DIR", file.path(PROJECT_DIR, "data"))
if (!dir.exists(DATA_DIR) && file.exists(file.path(PROJECT_DIR, "SWMHS 1031.RData"))) {
  DATA_DIR <- PROJECT_DIR
}
OUT_DIR <- Sys.getenv("ISOP_OUTPUT_DIR", file.path(PROJECT_DIR, "output_main_analysis"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

FIGURE_FONT <- Sys.getenv("ISOP_FIGURE_FONT", "Helvetica")

marker_cols <- c(
  "PGF2a_8", "PGF2a", "series_316", "series_369", "series_449",
  "dinor_isom", "dinor_metabolite"
)

multivariable_covars <- c(
  "Age_baseline", "Education", "EverDrk", "EverSmk", "BMI", "MET_total_wk",
  "use_of_vit", "use_of_NSAIDs", "Score_base", "Kcal", "family_CRC"
)
age_adjusted_covars <- c("Age_baseline")

manuscript_fig1_p <- list(
  "Cases diagnosed in all years" = c(overall = "0.001", nonlinear = "0.177"),
  "Cases diagnosed < 5 years" = c(overall = "<0.001", nonlinear = "0.018"),
  "Cases diagnosed 5-9 years" = c(overall = "0.136", nonlinear = "0.211"),
  "Cases diagnosed > 9 years" = c(overall = "0.434", nonlinear = "0.990")
)

manuscript_fig2_p <- list(
  "Cases diagnosed in all years" = c(overall = "<0.001", nonlinear = "0.088"),
  "Cases diagnosed < 5 years" = c(overall = "<0.001", nonlinear = "0.062"),
  "Cases diagnosed 5-9 years" = c(overall = "0.146", nonlinear = "0.111"),
  "Cases diagnosed > 9 years" = c(overall = "0.317", nonlinear = "0.993")
)

# Set to FALSE if figure labels should use newly computed p-values instead of
# the final accepted manuscript/table p-values.
USE_ACCEPTED_MANUSCRIPT_P_LABELS <- TRUE

# -----------------------------------------------------------------------------
# 1. Load and prepare SWHS/SMHS data
# -----------------------------------------------------------------------------
qc <- read_qc_file()
swmhs_raw <- load_swmhs_smhs()
swmhs <- prepare_isop_data(swmhs_raw, qc, sccs = FALSE)

marker_specs <- list(
  list(label = "5-F2t-IsoP", marker = "series_316", cv_cols = "series316_CV", median_col = "series316_median", center = TRUE),
  list(label = "15-F2t-IsoP", marker = "PGF2a_8", cv_cols = "iso8_CV", median_col = "iso8_median", center = TRUE),
  list(label = "15-F2t-IsoP-M", marker = "dinor_metabolite", cv_cols = "isop_m_CV", median_col = "isop_m_median", center = TRUE),
  list(label = "RPS-IsoP", marker = "Metaratio", cv_cols = c("iso8_CV", "isop_m_CV"), median_col = NA_character_, center = FALSE)
)

# -----------------------------------------------------------------------------
# 2. Main Table 1: overall marker associations in SWHS/SMHS
# -----------------------------------------------------------------------------
table1_swmhs <- bind_rows(lapply(marker_specs, function(sp) {
  bind_rows(
    run_marker_model(
      swmhs, swmhs, sp$label, sp$marker, sp$cv_cols, sp$median_col, sp$center,
      age_adjusted_covars, "Age-adjusted"
    ),
    run_marker_model(
      swmhs, swmhs, sp$label, sp$marker, sp$cv_cols, sp$median_col, sp$center,
      multivariable_covars, "Multivariable"
    )
  )
}))
write_csv_out(table1_swmhs, "Table1_SWHS_SMHS_marker_associations.csv")

# -----------------------------------------------------------------------------
# 3. Main Table 2: SWHS/SMHS analyses by diagnosis interval
# -----------------------------------------------------------------------------
time_subsets <- list(
  "Cases diagnosed in all years" = function(d) d,
  "Cases diagnosed < 5 years" = function(d) d %>% filter(.data$time_baseline_diagnosis_interval_0_5_9 == 1),
  "Cases diagnosed 5-9 years" = function(d) d %>% filter(.data$time_baseline_diagnosis_interval_0_5_9 == 2),
  "Cases diagnosed > 9 years" = function(d) d %>% filter(.data$time_baseline_diagnosis_interval_0_5_9 == 3)
)

table2_time <- bind_rows(lapply(marker_specs, function(sp) {
  bind_rows(lapply(names(time_subsets), function(subset_name) {
    dat0 <- make_marker_dataset(swmhs, sp$marker, sp$cv_cols, sp$median_col, sp$center)
    dat_sub <- time_subsets[[subset_name]](dat0)
    run_marker_model_on_dataset(
      dat_sub, swmhs, sp$label, sp$marker,
      multivariable_covars, "Multivariable", subset_name
    )
  }))
}))
write_csv_out(table2_time, "Table2_SWHS_SMHS_time_stratified_marker_associations.csv")

# -----------------------------------------------------------------------------
# 4. Main Table 3: oxidative stress index and individual biomarkers among cases
#    diagnosed within 5 years
# -----------------------------------------------------------------------------
pca_vars <- c("series_316", "oxodG_ng_mgCr", "oxoGuo_ng_mgCr")
if (all(pca_vars %in% names(swmhs))) {
  pca_cc <- stats::complete.cases(swmhs[, pca_vars])
  pca_fit <- stats::prcomp(swmhs[pca_cc, pca_vars], scale. = TRUE)
  swmhs$pca_index <- NA_real_
  swmhs$pca_index[pca_cc] <- as.numeric(predict(pca_fit, newdata = swmhs[pca_cc, pca_vars])[, 1])
  saveRDS(pca_fit, path_out("PCA_model_SWHS_SMHS_PC1.rds"))

  table3_specs <- list(
    list(label = "Index of OxS markers", marker = "pca_index", dat = swmhs, q_source = swmhs),
    list(label = "5-F2t-IsoP", marker = "series_316", dat = make_marker_dataset(swmhs, "series_316", "series316_CV", "series316_median", TRUE), q_source = swmhs),
    list(label = "8-oxo-dG", marker = "oxodG_ng_mgCr", dat = swmhs, q_source = swmhs),
    list(label = "8-oxo-Guo", marker = "oxoGuo_ng_mgCr", dat = swmhs, q_source = swmhs)
  )

  table3_index <- bind_rows(lapply(table3_specs, function(sp) {
    dat_sub <- sp$dat %>% filter(.data$time_baseline_diagnosis_interval_0_5_9 == 1)
    run_marker_model_on_dataset(
      dat_sub, sp$q_source, sp$label, sp$marker,
      multivariable_covars, "Multivariable", "Cases diagnosed < 5 years"
    )
  }))
  write_csv_out(table3_index, "Table3_OxS_index_and_individual_markers_less5_years.csv")
} else {
  warning("PCA variables were not all found; Table 3 and Figure 2 index analyses were skipped.")
}

# -----------------------------------------------------------------------------
# 5. SCCS external validation, if SCCS files are available
# -----------------------------------------------------------------------------
sccs_raw <- load_sccs()
if (!is.null(sccs_raw)) {
  sccs <- prepare_isop_data(sccs_raw, qc, sccs = TRUE)
  sccs_specs <- marker_specs[1:3]

  table1_sccs <- bind_rows(lapply(sccs_specs, function(sp) {
    bind_rows(
      run_marker_model(
        sccs, sccs, sp$label, sp$marker, sp$cv_cols, sp$median_col, sp$center,
        age_adjusted_covars, "Age-adjusted", "SCCS"
      ),
      run_marker_model(
        sccs, sccs, sp$label, sp$marker, sp$cv_cols, sp$median_col, sp$center,
        multivariable_covars, "Multivariable", "SCCS"
      )
    )
  }))
  write_csv_out(table1_sccs, "Table1_SCCS_external_validation_marker_associations.csv")

  if (exists("pca_fit") && all(pca_vars %in% names(sccs))) {
    pca_cc_sccs <- stats::complete.cases(sccs[, pca_vars])
    sccs$pca_index <- NA_real_
    sccs$pca_index[pca_cc_sccs] <- as.numeric(predict(pca_fit, newdata = sccs[pca_cc_sccs, pca_vars])[, 1])
    sccs_pca <- run_marker_model_on_dataset(
      sccs, sccs, "Index of OxS markers", "pca_index",
      multivariable_covars, "Multivariable", "SCCS external projection"
    )
    write_csv_out(sccs_pca, "SCCS_external_projection_PCA_index_association.csv")
  }
} else {
  message("SCCS files were not found; SCCS external validation outputs were skipped.")
}

# -----------------------------------------------------------------------------
# 6. Publication figures from accepted manuscript
# -----------------------------------------------------------------------------
fig1_y_breaks <- c(0.2, 0.4, 0.6, 0.8, 1, 1.5, 2, 2.5)
fig1_y_limits <- c(0.2, 2.5)
fig2_y_breaks <- c(0.2, 0.4, 0.6, 0.8, 1, 2, 3, 4, 5)
fig2_y_limits <- c(0.2, 5)

# Figure 1: 5-F2t-IsoP
fig1_dat <- make_marker_dataset(swmhs, "series_316", "series316_CV", "series316_median", TRUE)
fig1_panels <- lapply(names(time_subsets), function(subset_name) {
  dat_sub <- time_subsets[[subset_name]](fig1_dat)
  model_obj <- fit_rcs_model(dat_sub, "series_316", multivariable_covars)
  p_override <- if (USE_ACCEPTED_MANUSCRIPT_P_LABELS) manuscript_fig1_p[[subset_name]] else NULL
  build_spline_panel(
    model_obj, "series_316", swmhs, subset_name,
    "5-F2t-IsoP (ng/mg Cr)", fig1_y_breaks, fig1_y_limits, p_override
  )
})
fig1 <- make_four_panel_figure(fig1_panels)
save_publisher_line_art(fig1, "Figure1_5F2tIsoP", width_cm = 18.0, height_cm = 25.5)

# Figure 2: PCA index of OxS markers
if (exists("pca_fit") && "pca_index" %in% names(swmhs)) {
  fig2_panels <- lapply(names(time_subsets), function(subset_name) {
    dat_sub <- time_subsets[[subset_name]](swmhs)
    model_obj <- fit_rcs_model(dat_sub, "pca_index", multivariable_covars)
    p_override <- if (USE_ACCEPTED_MANUSCRIPT_P_LABELS) manuscript_fig2_p[[subset_name]] else NULL
    build_spline_panel(
      model_obj, "pca_index", swmhs, subset_name,
      "Index of markers", fig2_y_breaks, fig2_y_limits, p_override
    )
  })
  fig2 <- make_four_panel_figure(fig2_panels)
  save_publisher_line_art(fig2, "Figure2_OxS_Index", width_cm = 18.0, height_cm = 25.5)
}

message("Main analysis complete. Outputs written to: ", OUT_DIR)
