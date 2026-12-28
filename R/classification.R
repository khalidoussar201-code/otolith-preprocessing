make_fold_assignment <- function(population, group_id, k, seed, max_attempts = 100L) {
  population <- as.character(population); group_id <- as.character(group_id)
  classes <- sort(unique(population))
  group_levels <- unique(group_id)
  class_group_n <- vapply(classes, function(cl) length(unique(group_id[population == cl])), integer(1))
  k <- min(as.integer(k), min(class_group_n), length(group_levels))
  if (k < 2L) stop("Grouped validation requires at least two independent groups per population class; observed minimum = ", min(class_group_n))
  rows_by_group <- split(seq_along(group_id), factor(group_id, levels = group_levels))
  gc <- do.call(rbind, lapply(rows_by_group, function(ix) tabulate(match(population[ix], classes), nbins = length(classes))))
  rownames(gc) <- group_levels
  group_sizes <- rowSums(gc)
  for (attempt in seq_len(max_attempts)) {
    set.seed(seed + attempt - 1L)
    tie <- stats::runif(length(group_levels))
    ord <- order(-group_sizes, -apply(gc, 1L, max), tie)
    fold_counts <- matrix(0, nrow = k, ncol = length(classes))
    fold_sizes <- numeric(k)
    assignment <- setNames(integer(length(group_levels)), group_levels)
    target <- colSums(gc) / k
    target_n <- sum(group_sizes) / k
    for (position in seq_along(ord)) {
      g <- ord[position]
      if (position <= k) {
        f <- position
        assignment[g] <- f
        fold_counts[f, ] <- fold_counts[f, ] + gc[g, ]
        fold_sizes[f] <- fold_sizes[f] + group_sizes[g]
        next
      }
      score <- vapply(seq_len(k), function(f) {
        # Compare changes in total loss across folds. Scoring only the chosen
        # fold after insertion can favor filling one fold while others stay empty.
        before <- fold_counts[f, ] - target
        class_loss <- sum(((before + gc[g, ])^2 - before^2) / pmax(target, 1)^2)
        gap <- fold_sizes[f] - target_n
        size_loss <- ((gap + group_sizes[g])^2 - gap^2) / max(target_n, 1)^2
        class_loss + 0.2 * size_loss
      }, numeric(1))
      candidates <- which(score <= min(score) + 1e-12)
      f <- candidates[sample.int(length(candidates), 1L)]
      assignment[g] <- f
      fold_counts[f, ] <- fold_counts[f, ] + gc[g, ]
      fold_sizes[f] <- fold_sizes[f] + group_sizes[g]
    }
    row_fold <- unname(assignment[group_id])
    valid <- all(tabulate(row_fold, nbins = k) > 0L) &&
      all(vapply(seq_len(k), function(f) all(classes %in% population[row_fold != f]), logical(1)))
    if (valid) return(list(fold = row_fold, k = k, class_group_counts = class_group_n, attempt = attempt))
  }
  stop("Unable to construct grouped folds with every population represented in each training split. Reduce requested_folds or review independent group/class support.")
}

score_predictions <- function(truth, predicted, classes, weights = rep(1, length(truth))) {
  ok <- !is.na(truth) & !is.na(predicted) & is.finite(weights) & weights > 0
  truth <- factor(truth[ok], levels = classes)
  predicted <- factor(predicted[ok], levels = classes)
  weights <- weights[ok]
  weighted_cm <- matrix(0, nrow = length(classes), ncol = length(classes), dimnames = list(classes, classes))
  for (i in seq_along(truth)) weighted_cm[as.character(truth[i]), as.character(predicted[i])] <- weighted_cm[as.character(truth[i]), as.character(predicted[i])] + weights[i]
  support <- rowSums(weighted_cm)
  recall <- ifelse(support > 0, diag(weighted_cm) / pmax(support, 1), NA_real_)
  predicted_n <- colSums(weighted_cm)
  precision <- ifelse(predicted_n > 0, diag(weighted_cm) / pmax(predicted_n, 1), NA_real_)
  f1 <- ifelse(is.finite(precision + recall) & (precision + recall) > 0, 2 * precision * recall / (precision + recall), 0)
  supported <- support > 0
  c(balanced_accuracy = if (any(supported)) mean(recall[supported]) else NA_real_,
    macro_f1 = if (any(supported)) mean(f1[supported]) else NA_real_,
    accuracy = sum(diag(weighted_cm)) / max(sum(weighted_cm), 1),
    classes_present = sum(supported))
}

fit_predict_multinom <- function(x_train, y_train, x_test, decay, maxit, seed) {
  classes <- levels(y_train)
  if (!all(classes %in% as.character(y_train))) stop("Training split lacks one or more classes")
  means <- colMeans(x_train)
  sds <- apply(x_train, 2L, stats::sd)
  sds[!is.finite(sds) | sds <= 1e-12] <- 1
  xtr <- sweep(sweep(x_train, 2L, means, "-"), 2L, sds, "/")
  xte <- sweep(sweep(x_test, 2L, means, "-"), 2L, sds, "/")
  dtr <- as.data.frame(xtr, check.names = FALSE)
  dtr$y <- droplevels(y_train)
  dte <- as.data.frame(xte, check.names = FALSE)
  set.seed(seed)
  fit <- nnet::multinom(y ~ ., data = dtr, decay = decay, maxit = maxit,
                        trace = FALSE, MaxNWts = max(10000L, (ncol(xtr) + 1L) * length(classes) + 100L),
                        Hess = FALSE, summ = 0)
  if (!is.null(fit$convergence) && fit$convergence != 0) stop("nnet::multinom did not converge; no alternate model was substituted")
  pr <- tryCatch(stats::predict(fit, newdata = dte, type = "probs"), error = function(e) {
    stop(sprintf("Prediction failed (ntrain=%d, ntest=%d, predictors=%d, network=%s): %s",
      nrow(xtr), nrow(xte), ncol(xtr), paste(fit$n, collapse = "/"), conditionMessage(e)))
  })
  if (is.null(dim(pr))) {
    if (length(classes) == 2L && length(pr) == nrow(x_test)) {
      pr <- cbind(1 - as.numeric(pr), as.numeric(pr)); colnames(pr) <- classes
    } else if (length(pr) == nrow(x_test) * length(classes)) {
      pr <- matrix(as.numeric(pr), nrow = nrow(x_test), ncol = length(classes), byrow = TRUE)
      colnames(pr) <- classes
    } else {
      stop("Unexpected probability output dimensions from multinomial model")
    }
  }
  prob <- matrix(0, nrow = nrow(x_test), ncol = length(classes), dimnames = list(NULL, classes))
  prob[, intersect(colnames(pr), classes)] <- pr[, intersect(colnames(pr), classes), drop = FALSE]
  list(predicted = factor(classes[max.col(prob, ties.method = "first")], levels = classes), probability = prob)
}

predict_fold <- function(fold, assignment, ids, groups, y, matrices, repetition, cfg) {
  test <- which(assignment == fold)
  train <- which(assignment != fold)
  if (!length(test) || !length(train)) stop("Empty training or test split")
  if (length(intersect(groups[train], groups[test]))) stop("Group split between train and test")
  classes <- levels(y)
  rows <- lapply(seq_along(matrices), function(j) {
    X <- matrices[[j]]
    seed <- as.integer(cfg$random_seed) + repetition * 10000L + fold * 100L + j
    fit <- fit_predict_multinom(X[train,,drop = FALSE], y[train], X[test,,drop = FALSE],
                                cfg$ridge_decay, cfg$max_iterations, seed)
    pred <- data.frame(specimen_id = ids[test], population_true = as.character(y[test]),
                       population_predicted = as.character(fit$predicted),
                       pipeline = names(matrices)[j], repetition = repetition, fold = fold,
                       group_id = groups[test])
    pred[paste0("prob_", make.names(classes, unique = TRUE))] <- as.data.frame(fit$probability)
    pred
  })
  do.call(rbind, rows)
}

run_classification <- function(manifest, efd_wide, cfg, out_dirs) {
  meta <- manifest
  ids <- as.character(meta[[cfg$specimen_id_col]])
  classes <- sort(unique(as.character(meta[[cfg$population_col]])))
  wide <- efd_wide
  features <- grep("^[abcd]_h[0-9]+$", names(wide), value = TRUE)
  if (!length(features)) stop("No EFD descriptor columns available")
  # Identical complete specimen set across all four conditions.
  count <- table(wide$specimen_id, wide$pipeline)
  good_ids <- rownames(count)[apply(count[, PIPELINES, drop = FALSE] == 1L, 1L, all)]
  meta <- meta[match(good_ids, ids), , drop = FALSE]
  if (anyNA(meta[[cfg$specimen_id_col]])) stop("Descriptor/metadata join lost specimen identities")
  y_all <- factor(as.character(meta[[cfg$population_col]]), levels = classes)
  grp_all <- as.character(meta[[cfg$group_id_col]])
  if (anyNA(y_all) || anyNA(grp_all) || any(!nzchar(grp_all))) stop("Population/group labels must be present for all classified specimens")
  min_groups <- min(vapply(classes, function(cl) length(unique(grp_all[y_all == cl])), integer(1)))
  folds <- min(as.integer(cfg$requested_folds), min_groups)
  if (folds < 2L) stop("Cannot classify: fewer than two independent groups in at least one population class")
  prediction_rows <- list(); fold_rows <- list(); metric_rows <- list(); cm_rows <- list()
  total_tasks <- as.integer(cfg$repetitions) * folds * length(PIPELINES)
  cls_tracker <- progress_tracker(total_tasks, "classification", as.numeric(cfg$progress_interval_seconds %||% 5))
  # Align each condition once. Workers receive matrices and one shared split per fold.
  matrices <- setNames(lapply(PIPELINES, function(pipe) {
    part <- wide[wide$pipeline == pipe, , drop = FALSE]
    X <- as.matrix(part[match(good_ids, part$specimen_id), features, drop = FALSE])
    storage.mode(X) <- "double"
    if (any(!is.finite(X))) stop("Non-finite EFD predictors")
    X
  }), PIPELINES)
  for (rep in seq_len(as.integer(cfg$repetitions))) {
    assn <- make_fold_assignment(as.character(y_all), grp_all, folds,
                                 as.integer(cfg$random_seed) + rep * 1000L)
    fold_rows[[rep]] <- data.frame(specimen_id = good_ids, repetition = rep,
                                  fold = assn$fold, group_id = grp_all)
    args <- list(X = seq_len(assn$k), FUN = predict_fold, assignment = assn$fold,
                 ids = good_ids, groups = grp_all, y = y_all, matrices = matrices,
                 repetition = rep, cfg = cfg)
    if (requireNamespace("future.apply", quietly = TRUE) && future::nbrOfWorkers() > 1L) {
      prediction_rows[[rep]] <- do.call(future.apply::future_lapply, c(args, list(future.seed = TRUE)))
    } else {
      prediction_rows[[rep]] <- do.call(lapply, args)
    }
    prediction_rows[[rep]] <- do.call(rbind, prediction_rows[[rep]])
    cls_tracker$tick(assn$k * length(PIPELINES), detail = paste("repetition", rep))
  }
  cls_tracker$finish("classification completed")
  pred <- do.call(rbind, prediction_rows)
  fold_df <- do.call(rbind, fold_rows)
  for (rep in seq_len(as.integer(cfg$repetitions))) for (pipe in PIPELINES) {
    d <- pred[pred$repetition == rep & pred$pipeline == pipe, , drop = FALSE]
    sc <- score_predictions(d$population_true, d$population_predicted, classes)
    metric_rows[[length(metric_rows)+1L]] <- data.frame(pipeline=pipe, repetition=rep, as.list(sc), stringsAsFactors=FALSE)
    cm <- as.data.frame(table(factor(d$population_true,levels=classes), factor(d$population_predicted,levels=classes)), stringsAsFactors=FALSE)
    names(cm) <- c("population_true","population_predicted","n")
    cm$pipeline <- pipe; cm$repetition <- rep; cm_rows[[length(cm_rows)+1L]] <- cm
  }
  metrics <- do.call(rbind, metric_rows)
  cm_all <- do.call(rbind, cm_rows)
  avg <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy, classes_present) ~ pipeline, data=metrics,
    FUN=function(x) mean(x,na.rm=TRUE))
  sdtab <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline, data=metrics,
    FUN=function(x) stats::sd(x,na.rm=TRUE))
  names(sdtab)[-1L] <- paste0(names(sdtab)[-1L],"_sd_across_repetitions")
  summary <- merge(avg,sdtab,by="pipeline")
  class_rows <- list()
  for (pipe in PIPELINES) for (cl in classes) {
    d <- pred[pred$pipeline==pipe & pred$population_true==cl,]
    rec_by_rep <- vapply(seq_len(as.integer(cfg$repetitions)), function(r) {
      z <- d[d$repetition==r,]; mean(z$population_predicted==cl)
    }, numeric(1))
    class_rows[[length(class_rows)+1L]] <- data.frame(pipeline=pipe,population=cl,
      recall_mean=mean(rec_by_rep),recall_sd_across_repetitions=stats::sd(rec_by_rep),n_specimens=length(unique(d$specimen_id)),stringsAsFactors=FALSE)
  }
  class_perf <- do.call(rbind,class_rows)
  # Cluster bootstrap, retaining all repeated-CV predictions and their pairing.
  groups <- unique(pred$group_id); B <- as.integer(cfg$bootstrap_replicates)
  set.seed(as.integer(cfg$bootstrap_seed))
  boot_rows <- list()
  contrasts <- list(
    smoothing_when_scale_retained=c("smoothed_scale_retained","baseline_scale_retained"),
    scale_removal_without_smoothing=c("shape_only","baseline_scale_retained"),
    smoothing_after_scale_removal=c("smoothed_shape_only","shape_only"),
    scale_removal_when_smoothed=c("smoothed_shape_only","smoothed_scale_retained"))
  for (b in seq_len(B)) {
    draw <- sample(groups, length(groups), replace=TRUE)
    w <- table(factor(draw, levels=groups))
    if (any(w==0)) { # ordinary cluster bootstrap permits omitted groups
      names(w) <- groups
    }
    stat <- matrix(NA_real_, nrow=length(PIPELINES), ncol=2L, dimnames=list(PIPELINES,c("balanced_accuracy","macro_f1")))
    rep_stats <- array(NA_real_, dim=c(as.integer(cfg$repetitions),length(PIPELINES),2L),
                       dimnames=list(NULL,PIPELINES,c("balanced_accuracy","macro_f1")))
    valid <- TRUE
    for (r in seq_len(as.integer(cfg$repetitions))) for (p in PIPELINES) {
      d <- pred[pred$repetition==r & pred$pipeline==p,]
      weights <- as.numeric(w[match(d$group_id,groups)])
      sc <- score_predictions(d$population_true,d$population_predicted,classes,weights)
      rep_stats[r,p,] <- sc[c("balanced_accuracy","macro_f1")]
      if (any(!is.finite(rep_stats[r,p,])) || sc["classes_present"] < length(classes)) valid <- FALSE
    }
    if (!valid) next
    stat <- apply(rep_stats,c(2,3),mean)
    for (contrast in names(contrasts)) for (metric in c("balanced_accuracy","macro_f1")) {
      effect <- if (contrast == "smoothing_by_scale_interaction") NA_real_ else stat[contrasts[[contrast]][1L],metric]-stat[contrasts[[contrast]][2L],metric]
      boot_rows[[length(boot_rows)+1L]] <- data.frame(replicate=b,contrast=contrast,metric=metric,effect=effect)
    }
    for (metric in c("balanced_accuracy","macro_f1")) {
      interaction <- (stat["smoothed_shape_only",metric]-stat["shape_only",metric]) -
        (stat["smoothed_scale_retained",metric]-stat["baseline_scale_retained",metric])
      boot_rows[[length(boot_rows)+1L]] <- data.frame(replicate=b,contrast="smoothing_by_scale_interaction",metric=metric,effect=interaction)
    }
  }
  boot <- if(length(boot_rows)) do.call(rbind,boot_rows) else data.frame()
  # Point estimates from averages over the repeated, matched outer predictions.
  est <- setNames(summary$balanced_accuracy,summary$pipeline)
  f1est <- setNames(summary$macro_f1,summary$pipeline)
  comp_rows <- list()
  contrast_list <- c(contrasts,list(smoothing_by_scale_interaction=c("interaction","interaction")))
  for (co in names(contrast_list)) for (met in c("balanced_accuracy","macro_f1")) {
    if (co == "smoothing_by_scale_interaction") {
      estimate <- if(met=="balanced_accuracy") (est["smoothed_shape_only"]-est["shape_only"])-(est["smoothed_scale_retained"]-est["baseline_scale_retained"]) else (f1est["smoothed_shape_only"]-f1est["shape_only"])-(f1est["smoothed_scale_retained"]-f1est["baseline_scale_retained"])
      base_est <- if(met=="balanced_accuracy") est["smoothed_scale_retained"]-est["baseline_scale_retained"] else f1est["smoothed_scale_retained"]-f1est["baseline_scale_retained"]
      alt_est <- if(met=="balanced_accuracy") est["smoothed_shape_only"]-est["shape_only"] else f1est["smoothed_shape_only"]-f1est["shape_only"]
    } else {
      base_nm <- contrast_list[[co]][2L]; alt_nm <- contrast_list[[co]][1L]
      vv <- if(met=="balanced_accuracy") est else f1est
      base_est <- vv[base_nm]; alt_est <- vv[alt_nm]; estimate <- alt_est-base_est
    }
    bd <- boot[boot$contrast==co & boot$metric==met,"effect"]
    ci <- if(length(bd)>=20L) stats::quantile(bd,c(.025,.975),na.rm=TRUE,names=FALSE) else c(NA_real_,NA_real_)
    comp_rows[[length(comp_rows)+1L]] <- data.frame(contrast=co,metric=met,baseline_or_reference_estimate=as.numeric(base_est),
      alternative_or_comparison_estimate=as.numeric(alt_est),paired_effect=as.numeric(estimate),ci_lower=ci[1L],ci_upper=ci[2L],
      uncertainty_method="paired independent-group bootstrap of held-out predictions; percentile 95% interval",
      bootstrap_valid_replicates=length(bd),bootstrap_requested=B,
      limitation="Conditional on fitted repeated-CV out-of-fold predictions; does not include full retraining variability",stringsAsFactors=FALSE)
  }
  comparisons <- do.call(rbind,comp_rows)
  list(predictions=pred,folds=fold_df,metrics=metrics,summary=summary,confusion=cm_all,class_specific=class_perf,comparisons=comparisons)
}
