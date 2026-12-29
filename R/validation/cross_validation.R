# Project authors: Omar Ben Cherif and Khalid Oussar

run_classification <- function(manifest, efd_wide, cfg, out_dirs) {
  meta <- manifest
  ids <- as.character(meta[[cfg$specimen_id_col]])
  classes <- sort(unique(as.character(meta[[cfg$population_col]])))
  wide <- efd_wide
  features <- grep("^[abcd]_h[0-9]+$", names(wide), value = TRUE)
  if (!length(features)) {
    stop("No EFD descriptor columns available")
  }
  # Identical complete specimen set across all four conditions.
  count <- table(wide$specimen_id, wide$pipeline)
  good_ids <- rownames(count)[apply(
    count[, PIPELINES, drop = FALSE] == 1L,
    1L,
    all
  )]
  meta <- meta[match(good_ids, ids), , drop = FALSE]
  if (anyNA(meta[[cfg$specimen_id_col]])) {
    stop("Descriptor/metadata join lost specimen identities")
  }
  y_all <- factor(as.character(meta[[cfg$population_col]]), levels = classes)
  grp_all <- as.character(meta[[cfg$group_id_col]])
  if (anyNA(y_all) || anyNA(grp_all) || any(!nzchar(grp_all))) {
    stop("Population/group labels must be present for all classified specimens")
  }
  min_groups <- min(vapply(
    classes,
    function(cl) length(unique(grp_all[y_all == cl])),
    integer(1)
  ))
  folds <- min(as.integer(cfg$requested_folds), min_groups)
  if (folds < 2L) {
    stop(
      "Cannot classify: fewer than two independent groups in at least one population class"
    )
  }
  prediction_rows <- list()
  fold_rows <- list()
  metric_rows <- list()
  cm_rows <- list()
  total_tasks <- as.integer(cfg$repetitions) * folds * length(PIPELINES)
  cls_tracker <- progress_tracker(
    total_tasks,
    "classification",
    as.numeric(cfg$progress_interval_seconds %||% 5)
  )
  # Align each condition once. Workers receive matrices and one shared split per fold.
  matrices <- setNames(
    lapply(PIPELINES, function(pipe) {
      part <- wide[wide$pipeline == pipe, , drop = FALSE]
      X <- as.matrix(part[
        match(good_ids, part$specimen_id),
        features,
        drop = FALSE
      ])
      storage.mode(X) <- "double"
      if (any(!is.finite(X))) {
        stop("Non-finite EFD predictors")
      }
      X
    }),
    PIPELINES
  )
  for (rep in seq_len(as.integer(cfg$repetitions))) {
    assn <- make_fold_assignment(
      as.character(y_all),
      grp_all,
      folds,
      as.integer(cfg$random_seed) + rep * 1000L
    )
    fold_rows[[rep]] <- data.frame(
      specimen_id = good_ids,
      repetition = rep,
      fold = assn$fold,
      group_id = grp_all
    )
    args <- list(
      X = seq_len(assn$k),
      FUN = predict_fold,
      assignment = assn$fold,
      ids = good_ids,
      groups = grp_all,
      y = y_all,
      matrices = matrices,
      repetition = rep,
      cfg = cfg
    )
    if (
      requireNamespace("future.apply", quietly = TRUE) &&
        future::nbrOfWorkers() > 1L
    ) {
      prediction_rows[[rep]] <- do.call(
        future.apply::future_lapply,
        c(args, list(future.seed = TRUE))
      )
    } else {
      prediction_rows[[rep]] <- do.call(lapply, args)
    }
    prediction_rows[[rep]] <- do.call(rbind, prediction_rows[[rep]])
    cls_tracker$tick(
      assn$k * length(PIPELINES),
      detail = paste("repetition", rep)
    )
  }
  cls_tracker$finish("classification completed")
  pred <- do.call(rbind, prediction_rows)
  fold_df <- do.call(rbind, fold_rows)
  for (rep in seq_len(as.integer(cfg$repetitions))) {
    for (pipe in PIPELINES) {
      d <- pred[pred$repetition == rep & pred$pipeline == pipe, , drop = FALSE]
      sc <- score_predictions(
        d$population_true,
        d$population_predicted,
        classes
      )
      metric_rows[[length(metric_rows) + 1L]] <- data.frame(
        pipeline = pipe,
        repetition = rep,
        as.list(sc),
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
      cm$pipeline <- pipe
      cm$repetition <- rep
      cm_rows[[length(cm_rows) + 1L]] <- cm
    }
  }
  metrics <- do.call(rbind, metric_rows)
  cm_all <- do.call(rbind, cm_rows)
  avg <- aggregate(
    cbind(balanced_accuracy, macro_f1, accuracy, classes_present) ~ pipeline,
    data = metrics,
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  sdtab <- aggregate(
    cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline,
    data = metrics,
    FUN = function(x) stats::sd(x, na.rm = TRUE)
  )
  names(sdtab)[-1L] <- paste0(names(sdtab)[-1L], "_sd_across_repetitions")
  summary <- merge(avg, sdtab, by = "pipeline")
  class_rows <- list()
  for (pipe in PIPELINES) {
    for (cl in classes) {
      d <- pred[pred$pipeline == pipe & pred$population_true == cl, ]
      rec_by_rep <- vapply(
        seq_len(as.integer(cfg$repetitions)),
        function(r) {
          z <- d[d$repetition == r, ]
          mean(z$population_predicted == cl)
        },
        numeric(1)
      )
      class_rows[[length(class_rows) + 1L]] <- data.frame(
        pipeline = pipe,
        population = cl,
        recall_mean = mean(rec_by_rep),
        recall_sd_across_repetitions = stats::sd(rec_by_rep),
        n_specimens = length(unique(d$specimen_id)),
        stringsAsFactors = FALSE
      )
    }
  }
  class_perf <- do.call(rbind, class_rows)
  comparisons <- compare_conditions(pred, summary, classes, cfg)
  list(
    predictions = pred,
    folds = fold_df,
    metrics = metrics,
    summary = summary,
    confusion = cm_all,
    class_specific = class_perf,
    comparisons = comparisons
  )
}
