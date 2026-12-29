# Project authors: Omar Ben Cherif and Khalid Oussar

run_smoothing_analysis <- function(root) {
  cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
  output_root <- file.path(root, cfg$output_dir)
  active_manifest_setting <- if (
    !is.null(cfg$active_analysis_manifest) &&
      nzchar(as.character(cfg$active_analysis_manifest))
  ) {
    cfg$active_analysis_manifest
  } else {
    cfg$input_manifest
  }
  manifest_path <- resolve_path(active_manifest_setting, root)
  fold_path <- file.path(output_root, "classification", "fold_assignments.csv")
  param_path <- file.path(
    output_root,
    "reproducibility",
    "processing_parameters.csv"
  )
  if (!file.exists(manifest_path)) {
    stop(
      "Manifest not found: ",
      manifest_path,
      ". Run Stage 3 before this sensitivity test."
    )
  }
  if (!file.exists(fold_path)) {
    stop(
      "Saved fold assignments not found: ",
      fold_path,
      ". Run the primary experiment first so this test can reuse the exact folds."
    )
  }

  # Prefer the exact primary-run fitting settings, if its processing record exists.
  run_params <- if (file.exists(param_path)) {
    utils::read.csv(param_path, stringsAsFactors = FALSE)
  } else {
    data.frame()
  }
  recorded <- if (
    nrow(run_params) && all(c("parameter", "value") %in% names(run_params))
  ) {
    stats::setNames(
      as.character(run_params$value),
      as.character(run_params$parameter)
    )
  } else {
    character()
  }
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
  bootstrap_n <- as.integer(param_num(
    "bootstrap_replicates",
    cfg$bootstrap_replicates
  ))
  bootstrap_seed <- as.integer(param_num("bootstrap_seed", cfg$bootstrap_seed))

  manifest <- read_manifest(manifest_path, cfg)
  required <- c(
    cfg$specimen_id_col,
    cfg$population_col,
    cfg$group_id_col,
    cfg$contour_path_col
  )
  absent <- setdiff(required, names(manifest))
  if (length(absent)) {
    stop(
      "Manifest is missing required columns: ",
      paste(absent, collapse = ", ")
    )
  }
  ids <- as.character(manifest[[cfg$specimen_id_col]])
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Manifest specimen IDs must be present and unique")
  }
  if (
    anyNA(manifest[[cfg$population_col]]) ||
      any(!nzchar(as.character(manifest[[cfg$population_col]])))
  ) {
    stop("Manifest population labels must be complete")
  }
  if (
    anyNA(manifest[[cfg$group_id_col]]) ||
      any(!nzchar(as.character(manifest[[cfg$group_id_col]])))
  ) {
    stop("Manifest group IDs must be complete")
  }
  manifest[[cfg$contour_path_col]] <- vapply(
    as.character(manifest[[cfg$contour_path_col]]),
    resolve_path,
    character(1),
    root = root
  )
  if (any(!file.exists(manifest[[cfg$contour_path_col]]))) {
    stop(
      "At least one raw contour path from the manifest is missing; inspect the manifest and contour extraction outputs"
    )
  }

  folds <- utils::read.csv(
    fold_path,
    colClasses = c(specimen_id = "character", group_id = "character"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  fold_required <- c("specimen_id", "repetition", "fold", "group_id")
  fold_absent <- setdiff(fold_required, names(folds))
  if (length(fold_absent)) {
    stop(
      "Saved fold file is missing columns: ",
      paste(fold_absent, collapse = ", ")
    )
  }
  folds$specimen_id <- as.character(folds$specimen_id)
  folds$group_id <- as.character(folds$group_id)
  if (!setequal(unique(folds$specimen_id), ids)) {
    stop(
      "The current manifest specimen IDs do not exactly match the saved first-run fold file; refusing an unpaired comparison"
    )
  }
  manifest_group <- stats::setNames(
    as.character(manifest[[cfg$group_id_col]]),
    ids
  )
  if (any(folds$group_id != manifest_group[folds$specimen_id])) {
    stop(
      "Group IDs in the manifest differ from the saved fold assignments; refusing a non-matched comparison"
    )
  }
  repetitions <- sort(unique(as.integer(folds$repetition)))
  if (anyNA(repetitions)) {
    stop("Invalid repetition values in saved folds")
  }
  for (r in repetitions) {
    fr <- folds[as.integer(folds$repetition) == r, , drop = FALSE]
    if (anyDuplicated(fr$specimen_id) || !setequal(fr$specimen_id, ids)) {
      stop(
        "Saved fold repetition ",
        r,
        " does not contain each manifest specimen exactly once"
      )
    }
  }
  if (bootstrap_n < 20L) {
    stop(
      "At least 20 bootstrap replicates are required for useful paired intervals"
    )
  }

  classes <- sort(unique(as.character(manifest[[cfg$population_col]])))
  y <- factor(as.character(manifest[[cfg$population_col]]), levels = classes)
  groups <- as.character(manifest[[cfg$group_id_col]])
  levels_n <- as.integer(unlist(
    cfg$smoothing_sensitivity_iterations %||%
      c(0L, 100L, 150L, 200L, 400L, 700L)
  ))
  levels_n <- unique(levels_n[is.finite(levels_n) & levels_n >= 0L])
  if (!length(levels_n) || !0L %in% levels_n || any(diff(levels_n) < 0L)) {
    stop(
      "smoothing_sensitivity_iterations must be a non-empty ascending list containing 0"
    )
  }
  scale_modes <- c("scale_retained", "shape_only")
  grid <- build_smoothing_features(
    manifest,
    cfg,
    ids,
    levels_n,
    scale_modes,
    harmonics,
    point_count
  )
  X_by_condition <- grid$features
  condition_names <- names(X_by_condition)
  qc <- grid$qc
  predictions <- list()
  metric_rows <- list()
  confusion_rows <- list()
  class_rows <- list()
  pi <- mi <- ci <- kri <- 0L
  prob_cols <- paste0("prob_", make.names(classes, unique = TRUE))
  for (r in repetitions) {
    fr <- folds[as.integer(folds$repetition) == r, , drop = FALSE]
    fold_by_id <- stats::setNames(as.integer(fr$fold), fr$specimen_id)[ids]
    kfold <- sort(unique(as.integer(fr$fold)))
    for (f in kfold) {
      test <- which(fold_by_id == f)
      train <- which(fold_by_id != f)
      if (!length(test) || !length(train)) {
        stop("Empty train/test split in saved folds")
      }
      if (length(intersect(unique(groups[train]), unique(groups[test])))) {
        stop("Group leakage detected in saved folds")
      }
      if (!all(classes %in% as.character(y[train]))) {
        stop("A training split is missing a population class")
      }
      for (j in seq_along(condition_names)) {
        cname <- condition_names[j]
        x <- X_by_condition[[cname]]
        fitpred <- fit_predict_multinom(
          x[train, , drop = FALSE],
          y[train],
          x[test, , drop = FALSE],
          ridge_decay,
          max_iterations,
          cv_seed + r * 10000L + f * 100L
        )
        d <- data.frame(
          specimen_id = ids[test],
          population_true = as.character(y[test]),
          population_predicted = as.character(fitpred$predicted),
          pipeline = cname,
          repetition = r,
          fold = f,
          group_id = groups[test],
          stringsAsFactors = FALSE
        )
        for (p in seq_along(prob_cols)) {
          d[[prob_cols[p]]] <- fitpred$probability[, classes[p]]
        }
        pi <- pi + 1L
        predictions[[pi]] <- d
      }
    }
  }
  pred <- do.call(rbind, predictions)
  for (r in repetitions) {
    for (cname in condition_names) {
      d <- pred[pred$repetition == r & pred$pipeline == cname, , drop = FALSE]
      sc <- score_predictions(
        d$population_true,
        d$population_predicted,
        classes
      )
      mi <- mi + 1L
      metric_rows[[mi]] <- data.frame(
        pipeline = cname,
        repetition = r,
        balanced_accuracy = sc["balanced_accuracy"],
        macro_f1 = sc["macro_f1"],
        accuracy = sc["accuracy"],
        classes_present = sc["classes_present"],
        stringsAsFactors = FALSE
      )
      cm <- as.data.frame(
        table(
          factor(d$population_true, levels = classes),
          factor(d$population_predicted, levels = classes)
        ),
        stringsAsFactors = FALSE
      )
      names(cm) <- c("population_true", "population_predicted", "n")
      cm$pipeline <- cname
      cm$repetition <- r
      ci <- ci + 1L
      confusion_rows[[ci]] <- cm
    }
  }
  metrics <- do.call(rbind, metric_rows)
  confusion <- do.call(rbind, confusion_rows)
  for (cname in condition_names) {
    for (cl in classes) {
      d <- pred[
        pred$pipeline == cname & pred$population_true == cl,
        ,
        drop = FALSE
      ]
      by_rep <- vapply(
        repetitions,
        function(r) {
          z <- d[d$repetition == r, , drop = FALSE]
          mean(z$population_predicted == cl)
        },
        numeric(1)
      )
      class_rows[[length(class_rows) + 1L]] <- data.frame(
        pipeline = cname,
        population = cl,
        recall_mean = mean(by_rep),
        recall_sd_across_repetitions = stats::sd(by_rep),
        n_specimens = length(unique(d$specimen_id)),
        stringsAsFactors = FALSE
      )
    }
  }
  class_specific <- do.call(rbind, class_rows)
  mean_metrics <- aggregate(
    cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline,
    data = metrics,
    FUN = mean
  )
  sd_metrics <- aggregate(
    cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline,
    data = metrics,
    FUN = stats::sd
  )
  names(sd_metrics)[-1L] <- paste0(
    names(sd_metrics)[-1L],
    "_sd_across_repetitions"
  )
  summary <- merge(mean_metrics, sd_metrics, by = "pipeline", sort = FALSE)

  effects <- compare_iterations(
    pred,
    summary,
    groups,
    repetitions,
    classes,
    scale_modes,
    levels_n,
    bootstrap_seed,
    bootstrap_n
  )
  comparisons <- effects$comparisons
  bootstrap_effects <- effects$draws
  out_dir <- file.path(output_root, "smoothing_sensitivity")
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = FALSE))) {
    stop(
      "Output folder already contains files: ",
      out_dir,
      ". Move/archive it before rerunning so previous sensitivity results are not overwritten."
    )
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_csv(
    data.frame(
      smoothing_iterations = levels_n,
      description = ifelse(
        levels_n == 0L,
        "No added smoothing",
        "ShapeR-style weighted 3-point moving average"
      ),
      iterations_are_percentages = FALSE
    ),
    file.path(out_dir, "smoothing_parameters.csv")
  )
  write_csv(
    metrics,
    file.path(out_dir, "metrics_by_pipeline_and_repetition.csv")
  )
  write_csv(summary, file.path(out_dir, "metrics_summary.csv"))
  write_csv(class_specific, file.path(out_dir, "class_specific_recall.csv"))
  write_csv(confusion, file.path(out_dir, "confusion_matrices.csv"))
  write_csv(
    comparisons,
    file.path(out_dir, "paired_comparisons_vs_no_smoothing.csv")
  )
  write_csv(bootstrap_effects, file.path(out_dir, "bootstrap_effect_draws.csv"))
  write_csv(pred, file.path(out_dir, "out_of_fold_predictions.csv"))
  write_csv(qc, file.path(out_dir, "smoothing_geometry_qc.csv"))
  write_csv(
    unique(folds[folds$specimen_id %in% ids, fold_required]),
    file.path(out_dir, "fold_assignments_used.csv")
  )
  writeLines(
    c(
      "# ShapeR-style smoothing sensitivity analysis",
      "",
      software_credit,
      "",
      "This is a separate sensitivity analysis. The primary results were not modified.",
      "The filter is a circular weighted three-point moving average: 25% previous point, 50% current point, 25% next point, applied repeatedly to equal-perimeter-resampled contours.",
      paste0(
        "The tested values ",
        paste(levels_n[levels_n > 0L], collapse = ", "),
        " are iteration counts, not percentages. Zero iterations is the no-added-smoothing reference."
      ),
      "Each smoothing level was analyzed both with contour scale retained and after RMS-radius normalization. The first-run saved grouped folds and primary-run model settings were reused where available.",
      "See smoothing_geometry_qc.csv for measured perimeter/area changes and point displacement; iteration counts do not translate linearly into a percent of geometric smoothing.",
      "Paired bootstrap intervals condition on the saved out-of-fold predictions and do not include retraining variability. The highest-scoring smoothing level must not be presented as an unbiased model-selection result without a nested or independent validation step.",
      "No biological-covariate effect is estimated by this analysis."
    ),
    file.path(out_dir, "README.md")
  )
  message(
    "Smoothing sensitivity analysis complete. Results written to: ",
    out_dir
  )
  invisible(list(
    metrics = metrics,
    summary = summary,
    comparisons = comparisons,
    output_dir = out_dir
  ))
}
