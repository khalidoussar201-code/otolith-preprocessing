# Project authors: Omar Ben Cherif and Khalid Oussar

# Optional Stage 5: biological covariate sensitivity using the exact primary folds.
# Predictive association only; this is not a causal-effects analysis.

run_biological_sensitivity <- function(root, cfg) {
  outdir <- file.path(root, cfg$output_dir, "sensitivity")
  ensure_dir(outdir)
  manifest_path <- resolve_path(
    cfg$active_analysis_manifest %||% cfg$input_manifest,
    root
  )
  fold_path <- file.path(
    root,
    cfg$output_dir,
    "classification",
    "fold_assignments.csv"
  )
  efd_path <- file.path(
    root,
    cfg$output_dir,
    "descriptors",
    "efd_descriptors_wide.csv"
  )
  for (p in c(manifest_path, fold_path, efd_path)) {
    if (!file.exists(p)) {
      stop(
        "Required previous-stage output missing: ",
        p,
        ". Run input preparation, contour extraction, manifest building, and primary experiment first."
      )
    }
  }
  meta <- read_manifest(manifest_path, cfg)
  folds <- utils::read.csv(
    fold_path,
    colClasses = c(specimen_id = "character", group_id = "character"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  wide <- utils::read.csv(
    efd_path,
    colClasses = c(specimen_id = "character"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  idcol <- cfg$specimen_id_col
  popcol <- cfg$population_col
  groupcol <- cfg$group_id_col
  numeric_vars <- unlist(cfg$biological_numeric_predictors, use.names = FALSE)
  categorical_vars <- unlist(
    cfg$biological_categorical_predictors,
    use.names = FALSE
  )
  bio_vars <- unique(c(numeric_vars, categorical_vars))
  if (!length(bio_vars)) {
    stop("No biological predictors configured")
  }
  missing <- setdiff(c(idcol, popcol, groupcol, bio_vars), names(meta))
  if (length(missing)) {
    stop(
      "Manifest lacks configured field(s): ",
      paste(missing, collapse = ", ")
    )
  }
  forbidden <- c(
    idcol,
    popcol,
    groupcol,
    "site_id",
    "haul_id",
    "image_id",
    "contour_path"
  )
  if (any(bio_vars %in% forbidden)) {
    stop(
      "IDs, geographic labels, site/haul fields, and file paths must not be biological predictors: ",
      paste(intersect(bio_vars, forbidden), collapse = ", ")
    )
  }
  ids <- as.character(meta[[idcol]])
  if (anyDuplicated(ids)) {
    stop("Specimen IDs in analysis manifest are not unique")
  }
  classes <- sort(unique(as.character(meta[[popcol]])))
  features <- grep("^[abcd]_h[0-9]+$", names(wide), value = TRUE)
  if (!length(features)) {
    stop("No EFD columns found")
  }
  valid_ids <- Reduce(
    intersect,
    list(ids, as.character(folds$specimen_id), as.character(wide$specimen_id))
  )
  meta <- meta[match(valid_ids, ids), , drop = FALSE]
  ids <- as.character(meta[[idcol]])
  folds <- folds[folds$specimen_id %in% ids, , drop = FALSE]
  wide <- wide[wide$specimen_id %in% ids, , drop = FALSE]
  if (!length(ids)) {
    stop(
      "No specimen IDs overlap between manifest, primary folds, and EFD output"
    )
  }
  if (
    anyNA(folds$group_id) ||
      !identical(
        as.character(folds$group_id),
        as.character(meta[[groupcol]][match(folds$specimen_id, ids)])
      )
  ) {
    stop("Group IDs differ from the primary fold assignments")
  }
  # All model variants are evaluated on the same specimens and exact saved outer folds.
  variants <- list(efd_only = character(0), efd_plus_all_biology = bio_vars)
  if (isTRUE(cfg$biology_leave_one_covariate_out) && length(bio_vars) > 1L) {
    for (v in bio_vars) {
      variants[[paste0("efd_plus_biology_minus_", make.names(v))]] <- setdiff(
        bio_vars,
        v
      )
    }
  }
  pred_rows <- list()
  split_keys <- unique(folds[, c("repetition", "fold"), drop = FALSE])
  bio_tracker <- progress_tracker(
    length(PIPELINES) * nrow(split_keys) * length(variants),
    "biological models",
    as.numeric(cfg$progress_interval_seconds %||% 5)
  )
  for (pipe in PIPELINES) {
    dw <- wide[wide$pipeline == pipe, , drop = FALSE]
    dw <- dw[match(ids, dw$specimen_id), , drop = FALSE]
    if (anyNA(dw$specimen_id)) {
      stop("Missing EFD rows for pipeline ", pipe)
    }
    Xall <- as.matrix(dw[, features, drop = FALSE])
    storage.mode(Xall) <- "double"
    if (any(!is.finite(Xall))) {
      stop("Non-finite EFD feature for ", pipe)
    }
    for (s in seq_len(nrow(split_keys))) {
      rep <- split_keys$repetition[s]
      fold <- split_keys$fold[s]
      fa <- folds[folds$repetition == rep & folds$fold == fold, , drop = FALSE]
      test_ids <- as.character(fa$specimen_id)
      train_ids <- setdiff(ids, test_ids)
      ti <- match(test_ids, ids)
      ri <- match(train_ids, ids)
      if (anyNA(ti) || anyNA(ri) || !length(ti) || !length(ri)) {
        stop("Invalid saved fold mapping at repetition ", rep, ", fold ", fold)
      }
      y <- factor(as.character(meta[[popcol]]), levels = classes)
      if (!all(classes %in% as.character(y[ri]))) {
        stop("Training fold lacks a geographic class")
      }
      bio <- make_biological_design(
        meta[ri, , drop = FALSE],
        meta[ti, , drop = FALSE],
        numeric_vars,
        categorical_vars
      )
      for (vn in names(variants)) {
        included <- variants[[vn]]
        if (!length(included)) {
          xtr <- Xall[ri, , drop = FALSE]
          xte <- Xall[ti, , drop = FALSE]
        } else {
          # Subset the fold-local biological matrix to the requested covariate block(s).
          keep_cols <- c(
            if (length(intersect(included, numeric_vars))) {
              unlist(
                lapply(intersect(included, numeric_vars), function(v) {
                  c(
                    paste0("num_", make.names(v)),
                    paste0("missing_", make.names(v))
                  )
                }),
                use.names = FALSE
              )
            },
            unlist(
              lapply(intersect(included, categorical_vars), function(v) {
                grep(
                  paste0("^cat_", make.names(v), "_"),
                  colnames(bio$train),
                  value = TRUE
                )
              }),
              use.names = FALSE
            )
          )
          xtr <- cbind(
            Xall[ri, , drop = FALSE],
            bio$train[, keep_cols, drop = FALSE]
          )
          xte <- cbind(
            Xall[ti, , drop = FALSE],
            bio$test[, keep_cols, drop = FALSE]
          )
        }
        model_seed <- as.integer(cfg$random_seed) +
          as.integer(rep) * 100000L +
          as.integer(fold) * 1000L +
          match(pipe, PIPELINES) * 10L +
          match(vn, names(variants))
        fit <- fit_predict_multinom(
          xtr,
          y[ri],
          xte,
          cfg$ridge_decay,
          cfg$max_iterations,
          model_seed
        )
        ptrue <- fit$probability[cbind(
          seq_along(ti),
          match(as.character(y[ti]), classes)
        )]
        d <- data.frame(
          specimen_id = ids[ti],
          population_true = as.character(y[ti]),
          population_predicted = as.character(fit$predicted),
          pipeline = pipe,
          model = vn,
          repetition = rep,
          fold = fold,
          group_id = as.character(meta[[groupcol]][ti]),
          probability_true_class = ptrue,
          stringsAsFactors = FALSE
        )
        d$correct <- d$population_true == d$population_predicted
        for (j in seq_along(classes)) {
          d[[paste0(
            "prob_",
            make.names(classes, unique = TRUE)[j]
          )]] <- fit$probability[, classes[j]]
        }
        pred_rows[[length(pred_rows) + 1L]] <- d
        bio_tracker$tick(
          detail = paste0(
            "condition=",
            pipe,
            ", rep=",
            rep,
            ", fold=",
            fold,
            ", model=",
            vn
          )
        )
      }
    }
  }
  bio_tracker$finish("biological sensitivity completed")
  pred <- do.call(rbind, pred_rows)
  write.csv(
    pred,
    file.path(outdir, "biological_model_oof_predictions.csv"),
    row.names = FALSE,
    na = ""
  )
  metrics <- do.call(
    rbind,
    lapply(
      split(
        seq_len(nrow(pred)),
        interaction(pred$pipeline, pred$model, pred$repetition, drop = TRUE)
      ),
      function(ix) {
        z <- pred[ix, , drop = FALSE]
        sc <- score_predictions(
          z$population_true,
          z$population_predicted,
          classes
        )
        data.frame(
          pipeline = z$pipeline[1],
          model = z$model[1],
          repetition = z$repetition[1],
          as.list(sc),
          stringsAsFactors = FALSE
        )
      }
    )
  )
  write.csv(
    metrics,
    file.path(outdir, "biological_model_metrics_by_repetition.csv"),
    row.names = FALSE,
    na = ""
  )
  means <- aggregate(
    cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline + model,
    metrics,
    mean
  )
  sds <- aggregate(
    cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline + model,
    metrics,
    stats::sd
  )
  names(sds)[3:5] <- paste0(names(sds)[3:5], "_sd_across_repetitions")
  write.csv(
    merge(means, sds, by = c("pipeline", "model")),
    file.path(outdir, "biological_model_summary.csv"),
    row.names = FALSE,
    na = ""
  )
  write_biological_comparisons(
    pred,
    metrics,
    unique(meta[[groupcol]]),
    classes,
    variants,
    cfg,
    outdir
  )
  # Matched OOF changes by specimen and independent group; the same specimen is never counted as independent across pipelines/repetitions.
  a <- pred[pred$model == "efd_only", ]
  b <- pred[pred$model == "efd_plus_all_biology", ]
  key <- c("specimen_id", "pipeline", "repetition")
  pair <- merge(a, b, by = key, suffixes = c("_efd", "_bio"))
  pair$prediction_changed <- pair$population_predicted_efd !=
    pair$population_predicted_bio
  pair$correctness_change <- as.integer(pair$correct_bio) -
    as.integer(pair$correct_efd)
  pair$true_class_probability_change <- pair$probability_true_class_bio -
    pair$probability_true_class_efd
  pair$prediction_change_abs <- abs(pair$true_class_probability_change)
  specimen_summary <- aggregate(
    cbind(
      prediction_changed,
      correctness_change,
      true_class_probability_change,
      prediction_change_abs
    ) ~ specimen_id + pipeline + group_id_efd,
    pair,
    function(x) mean(as.numeric(x), na.rm = TRUE)
  )
  names(specimen_summary)[
    names(specimen_summary) == "group_id_efd"
  ] <- "group_id"
  specimen_summary <- merge(
    specimen_summary,
    meta[, c(idcol, bio_vars), drop = FALSE],
    by.x = "specimen_id",
    by.y = idcol,
    all.x = TRUE,
    sort = FALSE
  )
  write.csv(
    specimen_summary,
    file.path(outdir, "specimen_level_classification_change.csv"),
    row.names = FALSE,
    na = ""
  )
  group_summary <- aggregate(
    cbind(
      prediction_changed,
      correctness_change,
      true_class_probability_change
    ) ~ group_id + pipeline,
    specimen_summary,
    function(x) mean(as.numeric(x), na.rm = TRUE)
  )
  write.csv(
    group_summary,
    file.path(outdir, "independent_group_classification_change.csv"),
    row.names = FALSE,
    na = ""
  )
  notes <- c(
    "# Biological covariate sensitivity analysis",
    "",
    software_credit,
    "",
    "This optional stage compares EFD-only geographic classification with EFD plus biological metadata using the exact same group-aware outer folds saved by the primary experiment. It also fits leave-one-covariate-out ablations when enabled. Numeric imputation, missing-value handling, categorical encoding, and feature standardization are learned from training folds only.",
    "A positive paired score difference indicates incremental predictive association under these held-out groups. It is not a causal effect: age, size, sex, maturity, year, geography, and sampling practice can be confounded. Individual ablations are conditional on correlated covariates and may understate shared information.",
    "Specimen-level files show which OOF predictions changed, probability shifts for the true class, and correctness changes; group-level summaries aggregate related observations. Do not count repeated predictions or preprocessing variants as independent specimens.",
    "Kruskal-Wallis and ordinary correlation tests are not used as the primary test of predictive contribution because they do not isolate covariate value conditional on EFD and can mishandle grouped dependence. They may be added as pre-specified exploratory, group-aware analyses after the sampling unit and biological coding are verified.",
    "Review `biology_increment_group_bootstrap.csv`, `biological_covariate_ablation.csv`, `specimen_level_classification_change.csv`, and `independent_group_classification_change.csv`. All conclusions are predictive and conditional on the chosen grouping, model, and data availability."
  )
  writeLines(notes, file.path(outdir, "biological_sensitivity_report.md"))
  message("Biological sensitivity complete; see results/sensitivity/.")
  invisible(list(
    predictions = pred,
    metrics = metrics,
    specimen_changes = specimen_summary,
    group_changes = group_summary
  ))
}
