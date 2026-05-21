################################################################################
# Helper functions for MS-IsoP CRC Risk main analysis
################################################################################

get_script_dir <- function(default = getwd()) {
  cmd_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  if (!is.na(cmd_file) && nzchar(cmd_file)) dirname(normalizePath(cmd_file)) else default
}

check_required_packages <- function(required_pkgs) {
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Install required R packages before running this script: ",
      paste(missing_pkgs, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

load_required_packages <- function() {
  suppressPackageStartupMessages({
    library(rms)
    library(Hmisc)
    library(survival)
    library(ggplot2)
    library(dplyr)
    library(readr)
    library(patchwork)
    library(tibble)
  })
  invisible(TRUE)
}

path_in <- function(...) file.path(DATA_DIR, ...)

path_out <- function(...) file.path(OUT_DIR, ...)

fmt_p <- function(x) {
  if (length(x) == 0 || is.na(x)) return(NA_character_)
  if (x < 0.001) return("<0.001")
  sprintf("%.3f", x)
}

fmt_p_for_label <- function(x) {
  x <- as.character(x)
  if (is.na(x) || x == "NA") return("p = NA")
  if (grepl("^<", x)) return(paste("p", x))
  paste("p =", x)
}

fmt_or_ci <- function(x) {
  sprintf("%.2f (%.2f, %.2f)", x[1], x[2], x[3])
}

cv <- function(x) stats::sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE) * 100

read_qc_file <- function() {
  qc_file <- path_in("lsop in QCs.csv")
  if (!file.exists(qc_file)) {
    stop("Missing QC file: ", qc_file, call. = FALSE)
  }
  qc <- readr::read_csv(qc_file, show_col_types = FALSE, name_repair = "unique_quiet")
  if (!"Batch" %in% names(qc)) {
    stop("QC file must contain a Batch column.", call. = FALSE)
  }
  if (!all(marker_cols %in% names(qc))) {
    if (ncol(qc) >= 8) {
      names(qc)[2:8] <- marker_cols
    } else {
      stop("QC file does not contain the expected biomarker columns.", call. = FALSE)
    }
  }
  qc[qc == "interefence"] <- NA
  qc %>% mutate(across(all_of(marker_cols), as.numeric))
}

load_swmhs_smhs <- function() {
  rdata_file <- path_in("SWMHS 1031.RData")
  csv_file <- path_in("normalize_SWMHS.csv")

  if (file.exists(rdata_file)) {
    e <- new.env(parent = emptyenv())
    load(rdata_file, envir = e)
    if (exists("df_pre1", envir = e)) return(get("df_pre1", envir = e))
    if (exists("df_pre", envir = e)) return(get("df_pre", envir = e))
    stop("SWMHS 1031.RData did not contain df_pre1 or df_pre.", call. = FALSE)
  }

  if (file.exists(csv_file)) {
    return(readr::read_csv(csv_file, show_col_types = FALSE, name_repair = "unique_quiet"))
  }

  stop(
    "Could not find SWHS/SMHS analytic data. Expected SWMHS 1031.RData or normalize_SWMHS.csv in ",
    DATA_DIR,
    call. = FALSE
  )
}

load_sccs <- function() {
  csv_file <- path_in("normalize_SCCS.csv")
  rdata_file <- path_in("1014.RData")
  batch_file <- path_in("ID_batch.csv")

  # Prefer the RData source used in the original SCCS workflow. The CSV export is
  # kept only as a fallback because some local exports contain embedded nulls.
  if (file.exists(rdata_file)) {
    e <- new.env(parent = emptyenv())
    load(rdata_file, envir = e)
    if (!exists("df_pre", envir = e)) {
      stop("1014.RData did not contain df_pre.", call. = FALSE)
    }
    sccs <- get("df_pre", envir = e)
    if (file.exists(batch_file)) {
      id_batch <- readr::read_csv(batch_file, show_col_types = FALSE, name_repair = "unique_quiet") %>%
        filter(.data$Cohort == "SCCS")
      sccs <- left_join(sccs, id_batch, by = "ID")
    }
    return(sccs)
  }

  if (file.exists(csv_file)) {
    return(readr::read_csv(csv_file, show_col_types = FALSE, name_repair = "unique_quiet"))
  }

  NULL
}

prepare_isop_data <- function(dat, qc, sccs = FALSE) {
  missing_markers <- setdiff(marker_cols, names(dat))
  if (length(missing_markers) > 0) {
    stop("Analytic data are missing marker columns: ", paste(missing_markers, collapse = ", "), call. = FALSE)
  }
  if (!"Batch" %in% names(dat)) {
    stop("Analytic data must include Batch for QC CV filtering and median centering.", call. = FALSE)
  }

  dat <- dat %>% mutate(across(all_of(marker_cols), as.numeric))

  for (nm in c("PGF2a_8", "PGF2a", "series_449", "dinor_isom", "dinor_metabolite")) {
    dat[[nm]][dat[[nm]] < 0] <- 0.0025
  }

  dat <- dat %>%
    mutate(
      PGFratio = .data$PGF2a_8 / .data$PGF2a,
      Metaratio = .data$dinor_metabolite / .data$PGF2a_8,
      dinoratio = .data$dinor_isom / .data$PGF2a_8,
      Mixratio = (.data$dinor_isom + .data$dinor_metabolite) / .data$PGF2a_8
    )

  qc_cv <- qc %>%
    group_by(.data$Batch) %>%
    mutate(
      iso8_CV = cv(.data$PGF2a_8),
      iso_CV = cv(.data$PGF2a),
      series316_CV = cv(.data$series_316),
      series369_CV = cv(.data$series_369),
      series449_CV = cv(.data$series_449),
      dinor_CV = cv(.data$dinor_isom),
      isop_m_CV = cv(.data$dinor_metabolite)
    ) %>%
    ungroup()

  qc_median <- qc %>%
    group_by(.data$Batch) %>%
    mutate(
      iso8_median = median(.data$PGF2a_8, na.rm = TRUE),
      iso_median = median(.data$PGF2a, na.rm = TRUE),
      series316_median = median(.data$series_316, na.rm = TRUE),
      series369_median = median(.data$series_369, na.rm = TRUE),
      series449_median = median(.data$series_449, na.rm = TRUE),
      dinor_median = median(.data$dinor_isom, na.rm = TRUE),
      isop_m_median = median(.data$dinor_metabolite, na.rm = TRUE)
    ) %>%
    ungroup()

  cv_cols <- c("iso8_CV", "iso_CV", "series316_CV", "series369_CV", "series449_CV", "dinor_CV", "isop_m_CV")
  median_cols <- c("iso8_median", "iso_median", "series316_median", "series369_median", "series449_median", "dinor_median", "isop_m_median")

  dat <- dat %>% select(-any_of(c(cv_cols, median_cols)))
  qccv <- qc_cv %>% select("Batch", all_of(cv_cols)) %>% distinct()
  med <- qc_median %>% select("Batch", all_of(median_cols)) %>% distinct()

  # The original SCCS code recoded the appended SCCS QC batches to 1:21.
  if (isTRUE(sccs)) {
    idx_cv <- 101:min(nrow(qccv), 121)
    idx_med <- 101:min(nrow(med), 121)
    if (length(idx_cv) > 0) qccv$Batch[idx_cv] <- seq_along(idx_cv)
    if (length(idx_med) > 0) med$Batch[idx_med] <- seq_along(idx_med)
  }

  dat$Batch <- as.character(dat$Batch)
  qccv$Batch <- as.character(qccv$Batch)
  med$Batch <- as.character(med$Batch)

  out <- dat %>%
    left_join(qccv, by = "Batch") %>%
    left_join(med, by = "Batch")

  if ("ID" %in% names(out)) {
    out <- out %>% distinct(.data$ID, .keep_all = TRUE)
  }
  out
}

make_marker_dataset <- function(dat, marker, cv_cols = character(), median_col = NA_character_, center = TRUE) {
  out <- dat
  if (length(cv_cols) > 0) {
    for (cv_col in cv_cols) {
      if (!cv_col %in% names(out)) stop("Missing CV column: ", cv_col, call. = FALSE)
      out <- out %>% filter(.data[[cv_col]] < 20)
    }
  }
  if (isTRUE(center) && !is.na(median_col)) {
    if (!median_col %in% names(out)) stop("Missing QC median column: ", median_col, call. = FALSE)
    out[[marker]] <- out[[marker]] - out[[median_col]]
  }
  out
}

complete_model_data <- function(dat, marker, covars) {
  required <- c("fultime", "cancer_status", "Set_ID", marker, covars)
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0) {
    stop("Model data are missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  dat[stats::complete.cases(dat[, required]), , drop = FALSE]
}

fit_rcs_model <- function(dat, marker, covars) {
  dat <- complete_model_data(dat, marker, covars)
  if (nrow(dat) == 0) stop("No complete rows available for model: ", marker, call. = FALSE)

  dd <- withCallingHandlers(
    rms::datadist(dat),
    warning = function(w) {
      if (grepl(" is constant", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
  assign("dd_isop", dd, envir = .GlobalEnv)
  old_options <- options(datadist = "dd_isop")
  on.exit(options(old_options), add = TRUE)

  rhs <- paste(c(sprintf("rcs(%s, 3)", marker), covars, "strat(Set_ID)"), collapse = " + ")
  fml <- stats::as.formula(paste("Surv(fultime, cancer_status) ~", rhs))
  fit <- rms::cph(fml, data = dat, x = TRUE, y = TRUE)
  list(fit = fit, data = dat)
}

extract_model_p <- function(fit) {
  a <- anova(fit)
  c(overall = as.numeric(a[1, 3]), nonlinear = as.numeric(a[2, 3]))
}

summary_contrast <- function(fit, marker, reference, value) {
  sm <- do.call(summary, c(list(fit), stats::setNames(list(c(reference, value)), marker)))
  as.numeric(sm[2, c(4, 6, 7)])
}

extract_percentile_table <- function(model_obj, marker, q_source, q_marker = marker) {
  probs <- c(0.10, 0.30, 0.50, 0.70, 0.90)
  q <- stats::quantile(q_source[[q_marker]][q_source$cancer_status == 0], probs = probs, na.rm = TRUE)
  ref <- unname(q[3])

  vals <- lapply(q[-3], function(x) summary_contrast(model_obj$fit, marker, ref, unname(x)))
  p <- extract_model_p(model_obj$fit)

  tibble::tibble(
    N_used = nrow(model_obj$data),
    Cases = sum(model_obj$data$cancer_status == 1, na.rm = TRUE),
    Controls = sum(model_obj$data$cancer_status == 0, na.rm = TRUE),
    `10th vs 50th percentile` = fmt_or_ci(vals[[1]]),
    `30th vs 50th percentile` = fmt_or_ci(vals[[2]]),
    `50th percentile` = "Reference",
    `70th vs 50th percentile` = fmt_or_ci(vals[[3]]),
    `90th vs 50th percentile` = fmt_or_ci(vals[[4]]),
    `P for overall association` = fmt_p(p["overall"]),
    `P for nonlinear association` = fmt_p(p["nonlinear"]),
    `10th percentile value` = unname(q[1]),
    `30th percentile value` = unname(q[2]),
    `50th percentile value` = unname(q[3]),
    `70th percentile value` = unname(q[4]),
    `90th percentile value` = unname(q[5])
  )
}

run_marker_model <- function(dat, q_source, label, marker, cv_cols, median_col, center, covars, adjustment_label, subset_label = "All years") {
  analysis_dat <- make_marker_dataset(dat, marker, cv_cols, median_col, center)
  model_obj <- fit_rcs_model(analysis_dat, marker, covars)
  extract_percentile_table(model_obj, marker, q_source, marker) %>%
    mutate(
      Biomarker = label,
      Adjustment = adjustment_label,
      Subset = subset_label,
      .before = 1
    )
}

run_marker_model_on_dataset <- function(analysis_dat, q_source, label, marker, covars, adjustment_label, subset_label) {
  model_obj <- fit_rcs_model(analysis_dat, marker, covars)
  extract_percentile_table(model_obj, marker, q_source, marker) %>%
    mutate(
      Biomarker = label,
      Adjustment = adjustment_label,
      Subset = subset_label,
      .before = 1
    )
}

write_csv_out <- function(x, filename) {
  readr::write_csv(x, path_out(filename))
  invisible(x)
}

save_publisher_line_art <- function(plot, filename, width_cm = 18.0, height_cm = 25.5) {
  pdf_file <- path_out(paste0(filename, ".pdf"))
  png_file <- path_out(paste0(filename, "_preview_600dpi.png"))

  grDevices::pdf(
    pdf_file,
    width = width_cm / 2.54,
    height = height_cm / 2.54,
    family = FIGURE_FONT,
    bg = "white",
    useDingbats = FALSE
  )
  print(plot)
  grDevices::dev.off()

  ggplot2::ggsave(
    png_file, plot,
    width = width_cm, height = height_cm, units = "cm",
    dpi = 600, bg = "white"
  )
  invisible(pdf_file)
}

make_p_label <- function(overall, nonlinear) {
  paste0(
    "P for overall association ", fmt_p_for_label(overall),
    "\nP for nonlinear association ", fmt_p_for_label(nonlinear)
  )
}

prediction_grid <- function(model_obj, marker, q_source, q_marker = marker, probs = seq(0.02, 0.92, by = 0.001)) {
  q <- stats::quantile(q_source[[q_marker]][q_source$cancer_status == 0], probs = probs, na.rm = TRUE)
  ref_i <- which.min(abs(probs - 0.50))
  ref <- unname(q[ref_i])

  pred <- data.frame(or = NA_real_, low = NA_real_, high = NA_real_, x = unname(q))
  for (i in seq_along(q)) {
    pred[i, c("or", "low", "high")] <- summary_contrast(model_obj$fit, marker, ref, unname(q[i]))
  }
  names(pred)[names(pred) == "x"] <- marker
  pred
}

build_spline_panel <- function(model_obj, marker, q_source, title_text, x_label, y_breaks, y_limits, p_override = NULL) {
  pred <- prediction_grid(model_obj, marker, q_source)
  if (is.null(p_override)) {
    p <- fmt_p(extract_model_p(model_obj$fit))
    p_label <- make_p_label(p["overall"], p["nonlinear"])
  } else {
    p_label <- make_p_label(p_override["overall"], p_override["nonlinear"])
  }

  ggplot(pred, aes(x = .data[[marker]])) +
    geom_line(aes(y = .data$or), linewidth = 0.5, colour = "black") +
    geom_line(aes(y = .data$low), linewidth = 0.5, linetype = "dotdash", colour = "black") +
    geom_line(aes(y = .data$high), linewidth = 0.5, linetype = "dotdash", colour = "black") +
    geom_hline(yintercept = 1, linetype = 3, colour = "black") +
    scale_y_continuous(trans = "log10", breaks = y_breaks) +
    coord_cartesian(ylim = y_limits) +
    labs(x = x_label, y = "OR (95% CI) for CRC risk", title = title_text) +
    annotate("text", x = Inf, y = Inf, hjust = 1, vjust = 1, label = p_label, family = FIGURE_FONT, size = 3.5) +
    theme_classic(base_family = FIGURE_FONT) +
    theme(
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 10),
      plot.title = element_text(size = 11),
      plot.margin = margin(6, 7, 6, 7)
    )
}

make_four_panel_figure <- function(panel_plots) {
  (panel_plots[[1]] + panel_plots[[2]]) / (panel_plots[[3]] + panel_plots[[4]]) +
    patchwork::plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
    theme(
      text = element_text(family = FIGURE_FONT),
      plot.tag = element_text(face = "bold", size = 12, family = FIGURE_FONT),
      plot.tag.position = c(0.02, 0.98)
    )
}
