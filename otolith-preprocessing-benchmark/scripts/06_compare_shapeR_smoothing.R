# Stage 6: compare ShapeR-style contour smoothing iteration levels.
# Run from the opened .Rproj after a successful primary run:
#   source("scripts/06_compare_shapeR_smoothing.R")
# This script reads the active final-combination manifest, raw contour files, and saved CV folds.
# It does not modify images, metadata, the primary results, or the project config.

.find_smoothing_project_root <- function() {
  candidates <- c(getwd())
  frames <- sys.frames()
  if (length(frames)) {
    ofiles <- vapply(frames, function(fr) {
      if (is.null(fr$ofile)) "" else as.character(fr$ofile)[1L]
    }, character(1))
    ofiles <- ofiles[nzchar(ofiles)]
    for (f in ofiles) {
      f <- if (grepl("^(/|[A-Za-z]:[/\\\\])", f)) f else file.path(getwd(), f)
      f <- normalizePath(f, winslash = "/", mustWork = FALSE)
      candidates <- c(candidates, dirname(dirname(f)))
    }
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    f <- normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE)
    candidates <- c(candidates, dirname(dirname(f)))
  }
  candidates <- unique(normalizePath(candidates, winslash = "/", mustWork = FALSE))
  for (p in candidates) {
    if (file.exists(file.path(p, "config", "analysis_config.yml")) &&
        file.exists(file.path(p, "R", "otolith_pipeline.R"))) return(p)
  }
  stop("Open the Otolith_Preprocessing_Experiment.Rproj and run this script from the project, or set the working directory to the project root.")
}

.smoothing_project_root <- .find_smoothing_project_root()
source(file.path(.smoothing_project_root, "R", "otolith_pipeline.R"), local = .GlobalEnv)

# ShapeR's published/documented procedure uses a weighted 3-point circular
# moving average: 0.25*previous + 0.50*current + 0.25*next. The requested
# 100/150/200/400/700 values are iteration counts, not percentages. This function
# applies exactly n_iterations updates to an already equally spaced closed contour.
shapeR_weighted_smoothing <- function(xy, n_iterations) {
  out <- as.matrix(xy)
  n <- nrow(out)
  n_iterations <- as.integer(n_iterations)
  if (n < 3L || is.na(n_iterations) || n_iterations < 0L || any(!is.finite(out))) {
    stop("Invalid contour or smoothing iteration count")
  }
  if (n_iterations == 0L) return(out)
  for (iter in seq_len(n_iterations)) {
    previous <- out[c(n, seq_len(n - 1L)), , drop = FALSE]
    following <- out[c(2L:n, 1L), , drop = FALSE]
    out <- 0.50 * out + 0.25 * previous + 0.25 * following
  }
  colnames(out) <- c("x", "y")
  out
}

.fast_weighted_metrics <- function(d, weights, classes) {
  dd <- data.frame(
    truth = factor(d$population_true, levels = classes),
    predicted = factor(d$population_predicted, levels = classes),
    w = as.numeric(weights)
  )
  cm <- stats::xtabs(w ~ truth + predicted, data = dd, drop.unused = FALSE)
  support <- rowSums(cm)
  recall <- ifelse(support > 0, diag(cm) / pmax(support, 1), NA_real_)
  predicted_n <- colSums(cm)
  precision <- ifelse(predicted_n > 0, diag(cm) / pmax(predicted_n, 1), 0)
  f1 <- ifelse(is.finite(precision + recall) & precision + recall > 0,
               2 * precision * recall / (precision + recall), 0)
  c(balanced_accuracy = mean(recall, na.rm = TRUE), macro_f1 = mean(f1, na.rm = TRUE))
}

.run_shapeR_smoothing_sensitivity <- function(root) {
  cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
  output_root <- file.path(root, cfg$output_dir)
  active_manifest_setting <- if (!is.null(cfg$active_analysis_manifest) && nzchar(as.character(cfg$active_analysis_manifest))) cfg$active_analysis_manifest else cfg$input_manifest
  manifest_path <- resolve_path(active_manifest_setting, root)
  fold_path <- file.path(output_root, "classification", "fold_assignments.csv")
  param_path <- file.path(output_root, "reproducibility", "processing_parameters.csv")
  if (!file.exists(manifest_path)) stop("Manifest not found: ", manifest_path, ". Run Stage 3 before this sensitivity test.")
  if (!file.exists(fold_path)) stop("Saved fold assignments not found: ", fold_path, ". Run the primary experiment first so this test can reuse the exact folds.")

  # Prefer the exact primary-run fitting settings, if its processing record exists.
  run_params <- if (file.exists(param_path)) utils::read.csv(param_path, stringsAsFactors = FALSE) else data.frame()
  recorded <- if (nrow(run_params) && all(c("parameter", "value") %in% names(run_params))) {
    stats::setNames(as.character(run_params$value), as.character(run_params$parameter))
  } else character()
  param_num <- function(name, fallback) {
    if (name %in% names(recorded)) {
      z <- suppressWarnings(as.numeric(recorded[[name]]))
      if (length(z) == 1L && is.finite(z)) return(z)
    }
    as.numeric(fallback)
  }
  ridge_decay <- param_num("ridge_decay", cfg$ridge_decay)
  max_iterations <- as.integer(param_num("max_iterations", cfg$max_iterations))
  harmonics <- as.integer(param_num("harmonics", cfg$harmonics))
  point_count <- as.integer(param_num("point_count", cfg$point_count))
  cv_seed <- as.integer(param_num("random_seed", cfg$random_seed))
  bootstrap_n <- as.integer(param_num("bootstrap_replicates", cfg$bootstrap_replicates))
  bootstrap_seed <- as.integer(param_num("bootstrap_seed", cfg$bootstrap_seed))

  manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c(cfg$specimen_id_col, cfg$population_col, cfg$group_id_col, cfg$contour_path_col)
  absent <- setdiff(required, names(manifest))
  if (length(absent)) stop("Manifest is missing required columns: ", paste(absent, collapse = ", "))
  ids <- as.character(manifest[[cfg$specimen_id_col]])
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Manifest specimen IDs must be present and unique")
  if (anyNA(manifest[[cfg$population_col]]) || any(!nzchar(as.character(manifest[[cfg$population_col]])))) stop("Manifest population labels must be complete")
  if (anyNA(manifest[[cfg$group_id_col]]) || any(!nzchar(as.character(manifest[[cfg$group_id_col]])))) stop("Manifest group IDs must be complete")
  manifest[[cfg$contour_path_col]] <- vapply(as.character(manifest[[cfg$contour_path_col]]), resolve_path, character(1), root = root)
  if (any(!file.exists(manifest[[cfg$contour_path_col]]))) {
    stop("At least one raw contour path from the manifest is missing; inspect the manifest and contour extraction outputs")
  }

  folds <- utils::read.csv(fold_path, stringsAsFactors = FALSE, check.names = FALSE)
  fold_required <- c("specimen_id", "repetition", "fold", "group_id")
  fold_absent <- setdiff(fold_required, names(folds))
  if (length(fold_absent)) stop("Saved fold file is missing columns: ", paste(fold_absent, collapse = ", "))
  folds$specimen_id <- as.character(folds$specimen_id)
  folds$group_id <- as.character(folds$group_id)
  if (!setequal(unique(folds$specimen_id), ids)) stop("The current manifest specimen IDs do not exactly match the saved first-run fold file; refusing an unpaired comparison")
  manifest_group <- stats::setNames(as.character(manifest[[cfg$group_id_col]]), ids)
  if (any(folds$group_id != manifest_group[folds$specimen_id])) stop("Group IDs in the manifest differ from the saved fold assignments; refusing a non-matched comparison")
  repetitions <- sort(unique(as.integer(folds$repetition)))
  if (anyNA(repetitions)) stop("Invalid repetition values in saved folds")
  for (r in repetitions) {
    fr <- folds[as.integer(folds$repetition) == r, , drop = FALSE]
    if (anyDuplicated(fr$specimen_id) || !setequal(fr$specimen_id, ids)) stop("Saved fold repetition ", r, " does not contain each manifest specimen exactly once")
  }
  if (bootstrap_n < 20L) stop("At least 20 bootstrap replicates are required for useful paired intervals")

  classes <- sort(unique(as.character(manifest[[cfg$population_col]])))
  y <- factor(as.character(manifest[[cfg$population_col]]), levels = classes)
  groups <- as.character(manifest[[cfg$group_id_col]])
  levels_n <- as.integer(unlist(cfg$smoothing_sensitivity_iterations %||% c(0L, 100L, 150L, 200L, 400L, 700L)))
  levels_n <- unique(levels_n[is.finite(levels_n) & levels_n >= 0L])
  if (!length(levels_n) || !0L %in% levels_n || any(diff(levels_n) < 0L)) stop("smoothing_sensitivity_iterations must be a non-empty ascending list containing 0")
  scale_modes <- c("scale_retained", "shape_only")
  condition_names <- unlist(lapply(scale_modes, function(mode) {
    paste0("shapeR_n", levels_n, "_", mode)
  }), use.names = FALSE)
  feature_names <- unlist(lapply(seq_len(harmonics), function(h) paste0(c("a", "b", "c", "d"), "_h", sprintf("%02d", h))), use.names = FALSE)
  X_by_condition <- setNames(lapply(condition_names, function(x) matrix(NA_real_, nrow = length(ids), ncol = length(feature_names))), condition_names)
  qc_rows <- vector("list", length(ids) * length(levels_n))
  qci <- 0L

  message("Preparing raw contours with ShapeR-style smoothing levels: ", paste(levels_n, collapse = ", "), " iterations")
  for (i in seq_along(ids)) {
    raw <- read_xy(manifest[[cfg$contour_path_col]][i])
    cal_cols <- c(cfg$pixel_size_x_col, cfg$pixel_size_y_col, cfg$calibration_unit_col)
    calibrated <- FALSE
    if (all(cal_cols %in% names(manifest))) {
      px <- suppressWarnings(as.numeric(manifest[[cfg$pixel_size_x_col]][i]))
      py <- suppressWarnings(as.numeric(manifest[[cfg$pixel_size_y_col]][i]))
      unit <- as.character(manifest[[cfg$calibration_unit_col]][i])
      calibrated <- is.finite(px) && px > 0 && is.finite(py) && py > 0 && !is.na(unit) && nzchar(unit)
      if (calibrated) { raw[, 1L] <- raw[, 1L] * px; raw[, 2L] <- raw[, 2L] * py }
    }
    # Match the primary experiment's canonical orientation, phase, point count,
    # and centering before applying the smoothing sensitivity levels.
    can <- canonicalize_contour(clean_open_contour(raw))
    base <- resample_closed(can$xy, point_count)
    base <- sweep(base, 2L, colMeans(base), "-")
    base_rms <- rms_radius(base)
    base_geom <- polygon_geometry(base)
    for (n_iter in levels_n) {
      sm <- shapeR_weighted_smoothing(base, n_iter)
      sm_rms <- rms_radius(sm)
      geom <- polygon_geometry(sm)
      disp <- contour_displacement(base, sm)
      qci <- qci + 1L
      qc_rows[[qci]] <- data.frame(
        specimen_id = ids[i], smoothing_iterations = n_iter,
        calibrated_coordinates = calibrated, original_rms_radius = base_rms,
        smoothed_rms_radius = sm_rms,
        area_change_vs_unsmoothed = geom$area / max(base_geom$area, .Machine$double.eps) - 1,
        perimeter_change_vs_unsmoothed = geom$perimeter / max(base_geom$perimeter, .Machine$double.eps) - 1,
        mean_point_displacement = disp["mean_displacement"],
        q95_point_displacement = disp["q95_displacement"],
        max_point_displacement = disp["max_displacement"],
        stringsAsFactors = FALSE)
      for (mode in scale_modes) {
        z <- sm
        if (mode == "shape_only") z <- z / sm_rms
        cname <- paste0("shapeR_n", n_iter, "_", mode)
        X_by_condition[[cname]][i, ] <- as.numeric(t(polygon_efd(z, harmonics)))
      }
    }
    if (i %% 250L == 0L || i == length(ids)) message("Prepared ", i, " / ", length(ids), " specimens")
  }
  names(qc_rows) <- NULL
  qc <- do.call(rbind, qc_rows)
  if (any(!is.finite(as.matrix(qc[, c("area_change_vs_unsmoothed", "perimeter_change_vs_unsmoothed", "mean_point_displacement")]))) ||
      any(vapply(X_by_condition, function(x) any(!is.finite(x)), logical(1)))) stop("Non-finite geometry or EFD value; inspect raw contours before classification")

  predictions <- list(); metric_rows <- list(); confusion_rows <- list()
  class_rows <- list(); pi <- mi <- ci <- kri <- 0L
  prob_cols <- paste0("prob_", make.names(classes, unique = TRUE))
  for (r in repetitions) {
    fr <- folds[as.integer(folds$repetition) == r, , drop = FALSE]
    fold_by_id <- stats::setNames(as.integer(fr$fold), fr$specimen_id)[ids]
    kfold <- sort(unique(as.integer(fr$fold)))
    for (f in kfold) {
      test <- which(fold_by_id == f); train <- which(fold_by_id != f)
      if (!length(test) || !length(train)) stop("Empty train/test split in saved folds")
      if (length(intersect(unique(groups[train]), unique(groups[test])))) stop("Group leakage detected in saved folds")
      if (!all(classes %in% as.character(y[train]))) stop("A training split is missing a population class")
      for (j in seq_along(condition_names)) {
        cname <- condition_names[j]
        x <- X_by_condition[[cname]]
        fitpred <- fit_predict_multinom(x[train, , drop = FALSE], y[train], x[test, , drop = FALSE],
          ridge_decay, max_iterations, cv_seed + r * 10000L + f * 100L)
        d <- data.frame(specimen_id = ids[test], population_true = as.character(y[test]),
          population_predicted = as.character(fitpred$predicted), pipeline = cname,
          repetition = r, fold = f, group_id = groups[test], stringsAsFactors = FALSE)
        for (p in seq_along(prob_cols)) d[[prob_cols[p]]] <- fitpred$probability[, classes[p]]
        pi <- pi + 1L; predictions[[pi]] <- d
      }
    }
  }
  pred <- do.call(rbind, predictions)
  for (r in repetitions) for (cname in condition_names) {
    d <- pred[pred$repetition == r & pred$pipeline == cname, , drop = FALSE]
    sc <- score_predictions(d$population_true, d$population_predicted, classes)
    mi <- mi + 1L
    metric_rows[[mi]] <- data.frame(pipeline = cname, repetition = r,
      balanced_accuracy = sc["balanced_accuracy"], macro_f1 = sc["macro_f1"],
      accuracy = sc["accuracy"], classes_present = sc["classes_present"], stringsAsFactors = FALSE)
    cm <- as.data.frame(table(factor(d$population_true, levels = classes), factor(d$population_predicted, levels = classes)), stringsAsFactors = FALSE)
    names(cm) <- c("population_true", "population_predicted", "n")
    cm$pipeline <- cname; cm$repetition <- r
    ci <- ci + 1L; confusion_rows[[ci]] <- cm
  }
  metrics <- do.call(rbind, metric_rows)
  confusion <- do.call(rbind, confusion_rows)
  for (cname in condition_names) for (cl in classes) {
    d <- pred[pred$pipeline == cname & pred$population_true == cl, , drop = FALSE]
    by_rep <- vapply(repetitions, function(r) {
      z <- d[d$repetition == r, , drop = FALSE]
      mean(z$population_predicted == cl)
    }, numeric(1))
    class_rows[[length(class_rows) + 1L]] <- data.frame(
      pipeline = cname, population = cl, recall_mean = mean(by_rep),
      recall_sd_across_repetitions = stats::sd(by_rep),
      n_specimens = length(unique(d$specimen_id)), stringsAsFactors = FALSE)
  }
  class_specific <- do.call(rbind, class_rows)
  mean_metrics <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline,
    data = metrics, FUN = mean)
  sd_metrics <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline,
    data = metrics, FUN = stats::sd)
  names(sd_metrics)[-1L] <- paste0(names(sd_metrics)[-1L], "_sd_across_repetitions")
  summary <- merge(mean_metrics, sd_metrics, by = "pipeline", sort = FALSE)

  # Paired group bootstrap of the saved out-of-fold predictions. The same group
  # draw is used for every smoothing level, scale treatment, and CV repetition.
  set.seed(bootstrap_seed)
  group_levels <- unique(groups)
  pred_cache <- split(pred, paste(pred$repetition, pred$pipeline, sep = "::"))
  contrast_rows <- list(); boot_distributions <- list(); bi <- 0L
  for (mode in scale_modes) for (n_iter in levels_n[-1L]) {
    alternative <- paste0("shapeR_n", n_iter, "_", mode)
    reference <- paste0("shapeR_n0_", mode)
    contrast <- paste0(alternative, "_vs_", reference)
    effect_point <- setNames(numeric(2L), c("balanced_accuracy", "macro_f1"))
    s_alt <- summary[summary$pipeline == alternative, ]
    s_ref <- summary[summary$pipeline == reference, ]
    effect_point[] <- c(s_alt$balanced_accuracy - s_ref$balanced_accuracy,
                        s_alt$macro_f1 - s_ref$macro_f1)
    boot_mat <- matrix(NA_real_, nrow = bootstrap_n, ncol = 2L,
                       dimnames = list(NULL, c("balanced_accuracy", "macro_f1")))
    for (b in seq_len(bootstrap_n)) {
      draw <- sample(group_levels, length(group_levels), replace = TRUE)
      group_w <- table(factor(draw, levels = group_levels))
      names(group_w) <- group_levels
      delta_by_rep <- matrix(NA_real_, nrow = length(repetitions), ncol = 2L,
                             dimnames = list(NULL, c("balanced_accuracy", "macro_f1")))
      valid <- TRUE
      for (ri in seq_along(repetitions)) {
        r <- repetitions[ri]
        d0 <- pred_cache[[paste(r, reference, sep = "::")]]
        d1 <- pred_cache[[paste(r, alternative, sep = "::")]]
        s0 <- .fast_weighted_metrics(d0, group_w[d0$group_id], classes)
        s1 <- .fast_weighted_metrics(d1, group_w[d1$group_id], classes)
        if (any(!is.finite(c(s0, s1)))) { valid <- FALSE; break }
        delta_by_rep[ri, ] <- s1 - s0
      }
      if (valid) boot_mat[b, ] <- colMeans(delta_by_rep)
    }
    for (met in colnames(boot_mat)) {
      vals <- boot_mat[, met]
      vals <- vals[is.finite(vals)]
      ci <- if (length(vals) >= 20L) stats::quantile(vals, c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
      bi <- bi + 1L
      contrast_rows[[bi]] <- data.frame(
        contrast = contrast, metric = met, paired_effect = effect_point[met],
        ci_lower = ci[1L], ci_upper = ci[2L],
        bootstrap_valid_replicates = length(vals), bootstrap_requested = bootstrap_n,
        uncertainty_method = "paired independent-group bootstrap of saved out-of-fold predictions",
        limitation = "Conditional on these fitted predictions; does not include retraining variability",
        stringsAsFactors = FALSE)
      boot_distributions[[paste(contrast, met, sep = "::")]] <- data.frame(
        contrast = contrast, metric = met, replicate = seq_along(vals), effect = vals)
    }
  }
  comparisons <- do.call(rbind, contrast_rows)
  bootstrap_effects <- do.call(rbind, boot_distributions)

  out_dir <- file.path(output_root, "smoothing_sensitivity")
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = FALSE))) {
    stop("Output folder already contains files: ", out_dir, ". Move/archive it before rerunning so previous sensitivity results are not overwritten.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_csv(data.frame(smoothing_iterations = levels_n,
    description = ifelse(levels_n == 0L, "No added smoothing", "ShapeR-style weighted 3-point moving average"),
    iterations_are_percentages = FALSE), file.path(out_dir, "smoothing_parameters.csv"))
  write_csv(metrics, file.path(out_dir, "metrics_by_pipeline_and_repetition.csv"))
  write_csv(summary, file.path(out_dir, "metrics_summary.csv"))
  write_csv(class_specific, file.path(out_dir, "class_specific_recall.csv"))
  write_csv(confusion, file.path(out_dir, "confusion_matrices.csv"))
  write_csv(comparisons, file.path(out_dir, "paired_comparisons_vs_no_smoothing.csv"))
  write_csv(bootstrap_effects, file.path(out_dir, "bootstrap_effect_draws.csv"))
  write_csv(pred, file.path(out_dir, "out_of_fold_predictions.csv"))
  write_csv(qc, file.path(out_dir, "smoothing_geometry_qc.csv"))
  write_csv(unique(folds[folds$specimen_id %in% ids, fold_required]), file.path(out_dir, "fold_assignments_used.csv"))
  writeLines(c(
    "# ShapeR-style smoothing sensitivity analysis", "",
    "This is a separate sensitivity analysis. The primary results were not modified.",
    "The filter is a circular weighted three-point moving average: 25% previous point, 50% current point, 25% next point, applied repeatedly to equal-perimeter-resampled contours.",
    paste0("The tested values ", paste(levels_n[levels_n > 0L], collapse = ", "), " are iteration counts, not percentages. Zero iterations is the no-added-smoothing reference."),
    "Each smoothing level was analyzed both with contour scale retained and after RMS-radius normalization. The first-run saved grouped folds and primary-run model settings were reused where available.",
    "See smoothing_geometry_qc.csv for measured perimeter/area changes and point displacement; iteration counts do not translate linearly into a percent of geometric smoothing.",
    "Paired bootstrap intervals condition on the saved out-of-fold predictions and do not include retraining variability. The highest-scoring smoothing level must not be presented as an unbiased model-selection result without a nested or independent validation step.",
    "No biological-covariate effect is estimated by this analysis."
  ), file.path(out_dir, "README.md"))
  message("Smoothing sensitivity analysis complete. Results written to: ", out_dir)
  invisible(list(metrics = metrics, summary = summary, comparisons = comparisons, output_dir = out_dir))
}

if ("--self-test" %in% commandArgs(trailingOnly = TRUE)) {
  xy <- cbind(cos(seq(0, 2 * pi, length.out = 257L)[-257L]), sin(seq(0, 2 * pi, length.out = 257L)[-257L]))
  stopifnot(isTRUE(all.equal(shapeR_weighted_smoothing(xy, 0L), xy)))
  stopifnot(nrow(shapeR_weighted_smoothing(xy, 100L)) == nrow(xy))
  stopifnot(max(abs(shapeR_weighted_smoothing(xy, 100L))) <= max(abs(xy)) + 1e-10)
  cat("PASS: ShapeR-style periodic smoother syntax and synthetic geometry checks. No study data were read.\n")
} else {
  .run_shapeR_smoothing_sensitivity(.smoothing_project_root)
}
