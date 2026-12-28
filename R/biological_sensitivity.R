# Optional Stage 5: biological covariate sensitivity using the exact primary folds.
# Predictive association only; this is not a causal-effects analysis.

bio_parse_numeric <- function(x) {
  z <- trimws(as.character(x)); z[z %in% c("", "NA", "N/A", "-1")] <- NA_character_
  z <- gsub(",", ".", z, fixed = TRUE)
  suppressWarnings(as.numeric(z))
}

make_biological_design <- function(train_meta, test_meta, numeric_vars, categorical_vars) {
  ntr <- nrow(train_meta); nte <- nrow(test_meta)
  nmat <- list(); ctrain <- list(); ctest <- list()
  for (v in numeric_vars) {
    if (!v %in% names(train_meta) || !v %in% names(test_meta)) stop("Configured numeric biological field is missing: ", v)
    tr <- bio_parse_numeric(train_meta[[v]]); te <- bio_parse_numeric(test_meta[[v]])
    med <- if (any(is.finite(tr))) stats::median(tr[is.finite(tr)]) else 0
    tr[!is.finite(tr)] <- med; te[!is.finite(te)] <- med
    nmat[[paste0("num_", make.names(v))]] <- tr
    # Include a missingness indicator using training-derived values; missingness may itself be informative.
    nmat[[paste0("missing_", make.names(v))]] <- as.numeric(!is.finite(bio_parse_numeric(train_meta[[v]])))
    attr(nmat[[paste0("num_", make.names(v))]], "test") <- te
    attr(nmat[[paste0("missing_", make.names(v))]], "test") <- as.numeric(!is.finite(bio_parse_numeric(test_meta[[v]])))
  }
  if (length(numeric_vars)) {
    trn <- do.call(cbind, lapply(nmat, identity))
    ten <- do.call(cbind, lapply(nmat, function(z) attr(z, "test")))
    colnames(trn) <- colnames(ten) <- names(nmat)
  } else {
    trn <- matrix(numeric(0), nrow = ntr, ncol = 0L)
    ten <- matrix(numeric(0), nrow = nte, ncol = 0L)
  }
  for (v in categorical_vars) {
    if (!v %in% names(train_meta) || !v %in% names(test_meta)) stop("Configured categorical biological field is missing: ", v)
    tr <- trimws(as.character(train_meta[[v]])); te <- trimws(as.character(test_meta[[v]]))
    tr[is.na(tr) | !nzchar(tr) | tr == "-1"] <- "__MISSING__"
    te[is.na(te) | !nzchar(te) | te == "-1"] <- "__MISSING__"
    lev <- unique(tr)
    if (!length(lev)) lev <- "__MISSING__"
    mode <- names(which.max(table(factor(tr, levels = lev))))[1L]
    unseen <- !te %in% lev
    te[unseen] <- mode
    dtr <- data.frame(z = factor(tr, levels = lev))
    dte <- data.frame(z = factor(te, levels = lev))
    mmtr <- stats::model.matrix(~ z - 1, data = dtr)
    mmte <- stats::model.matrix(~ z - 1, data = dte)
    colnames(mmtr) <- paste0("cat_", make.names(v), "_", make.names(lev))
    colnames(mmte) <- colnames(mmtr)
    ctrain[[v]] <- mmtr; ctest[[v]] <- mmte
  }
  if (length(categorical_vars)) {
    ctr <- do.call(cbind, ctrain); cte <- do.call(cbind, ctest)
  } else {
    ctr <- matrix(numeric(0), nrow = ntr, ncol = 0L)
    cte <- matrix(numeric(0), nrow = nte, ncol = 0L)
  }
  list(train = cbind(trn, ctr), test = cbind(ten, cte))
}

fast_weighted_scores <- function(truth, predicted, classes, weights = rep(1, length(truth))) {
  it <- match(as.character(truth), classes); ip <- match(as.character(predicted), classes)
  ok <- !is.na(it) & !is.na(ip) & is.finite(weights) & weights > 0
  k <- length(classes)
  cm <- stats::xtabs(weights[ok] ~ factor(it[ok], levels = seq_len(k)) + factor(ip[ok], levels = seq_len(k)))
  dimnames(cm) <- list(classes, classes)
  support <- rowSums(cm); rec <- ifelse(support > 0, diag(cm) / pmax(support, 1), NA_real_)
  predicted_n <- colSums(cm); prec <- ifelse(predicted_n > 0, diag(cm) / pmax(predicted_n, 1), 0)
  f1 <- ifelse(is.finite(prec + rec) & (prec + rec) > 0, 2 * prec * rec / (prec + rec), 0)
  c(balanced_accuracy = if (any(support > 0)) mean(rec[support > 0]) else NA_real_,
    macro_f1 = mean(f1), accuracy = sum(diag(cm)) / max(sum(cm), 1), classes_present = sum(support > 0))
}

run_biological_sensitivity <- function(root, cfg) {
  outdir <- file.path(root, cfg$output_dir, "sensitivity")
  ensure_dir(outdir)
  manifest_path <- resolve_path(cfg$active_analysis_manifest %||% cfg$input_manifest, root)
  fold_path <- file.path(root, cfg$output_dir, "classification", "fold_assignments.csv")
  efd_path <- file.path(root, cfg$output_dir, "descriptors", "efd_descriptors_wide.csv")
  for (p in c(manifest_path, fold_path, efd_path)) if (!file.exists(p)) stop("Required previous-stage output missing: ", p, ". Run input preparation, contour extraction, manifest building, and primary experiment first.")
  meta <- read_manifest(manifest_path, cfg)
  folds <- utils::read.csv(fold_path, colClasses = c(specimen_id = "character", group_id = "character"), stringsAsFactors = FALSE, check.names = FALSE)
  wide <- utils::read.csv(efd_path, colClasses = c(specimen_id = "character"), stringsAsFactors = FALSE, check.names = FALSE)
  idcol <- cfg$specimen_id_col; popcol <- cfg$population_col; groupcol <- cfg$group_id_col
  numeric_vars <- unlist(cfg$biological_numeric_predictors, use.names = FALSE)
  categorical_vars <- unlist(cfg$biological_categorical_predictors, use.names = FALSE)
  bio_vars <- unique(c(numeric_vars, categorical_vars))
  if (!length(bio_vars)) stop("No biological predictors configured")
  missing <- setdiff(c(idcol, popcol, groupcol, bio_vars), names(meta))
  if (length(missing)) stop("Manifest lacks configured field(s): ", paste(missing, collapse = ", "))
  forbidden <- c(idcol, popcol, groupcol, "site_id", "haul_id", "image_id", "contour_path")
  if (any(bio_vars %in% forbidden)) stop("IDs, geographic labels, site/haul fields, and file paths must not be biological predictors: ", paste(intersect(bio_vars, forbidden), collapse = ", "))
  ids <- as.character(meta[[idcol]])
  if (anyDuplicated(ids)) stop("Specimen IDs in analysis manifest are not unique")
  classes <- sort(unique(as.character(meta[[popcol]])))
  features <- grep("^[abcd]_h[0-9]+$", names(wide), value = TRUE)
  if (!length(features)) stop("No EFD columns found")
  valid_ids <- Reduce(intersect, list(ids, as.character(folds$specimen_id), as.character(wide$specimen_id)))
  meta <- meta[match(valid_ids, ids), , drop = FALSE]
  ids <- as.character(meta[[idcol]])
  folds <- folds[folds$specimen_id %in% ids, , drop = FALSE]
  wide <- wide[wide$specimen_id %in% ids, , drop = FALSE]
  if (!length(ids)) stop("No specimen IDs overlap between manifest, primary folds, and EFD output")
  if (anyNA(folds$group_id) || !identical(as.character(folds$group_id),
      as.character(meta[[groupcol]][match(folds$specimen_id, ids)])))
    stop("Group IDs differ from the primary fold assignments")
  # All model variants are evaluated on the same specimens and exact saved outer folds.
  variants <- list(efd_only = character(0), efd_plus_all_biology = bio_vars)
  if (isTRUE(cfg$biology_leave_one_covariate_out) && length(bio_vars) > 1L) {
    for (v in bio_vars) variants[[paste0("efd_plus_biology_minus_", make.names(v))]] <- setdiff(bio_vars, v)
  }
  pred_rows <- list(); split_keys <- unique(folds[, c("repetition", "fold"), drop = FALSE])
  bio_tracker <- progress_tracker(length(PIPELINES) * nrow(split_keys) * length(variants),
    "biological models", as.numeric(cfg$progress_interval_seconds %||% 5))
  for (pipe in PIPELINES) {
    dw <- wide[wide$pipeline == pipe, , drop = FALSE]
    dw <- dw[match(ids, dw$specimen_id), , drop = FALSE]
    if (anyNA(dw$specimen_id)) stop("Missing EFD rows for pipeline ", pipe)
    Xall <- as.matrix(dw[, features, drop = FALSE]); storage.mode(Xall) <- "double"
    if (any(!is.finite(Xall))) stop("Non-finite EFD feature for ", pipe)
    for (s in seq_len(nrow(split_keys))) {
      rep <- split_keys$repetition[s]; fold <- split_keys$fold[s]
      fa <- folds[folds$repetition == rep & folds$fold == fold, , drop = FALSE]
      test_ids <- as.character(fa$specimen_id); train_ids <- setdiff(ids, test_ids)
      ti <- match(test_ids, ids); ri <- match(train_ids, ids)
      if (anyNA(ti) || anyNA(ri) || !length(ti) || !length(ri)) stop("Invalid saved fold mapping at repetition ", rep, ", fold ", fold)
      y <- factor(as.character(meta[[popcol]]), levels = classes)
      if (!all(classes %in% as.character(y[ri]))) stop("Training fold lacks a geographic class")
      bio <- make_biological_design(meta[ri, , drop = FALSE], meta[ti, , drop = FALSE], numeric_vars, categorical_vars)
      for (vn in names(variants)) {
        included <- variants[[vn]]
        if (!length(included)) {
          xtr <- Xall[ri, , drop = FALSE]; xte <- Xall[ti, , drop = FALSE]
        } else {
          # Subset the fold-local biological matrix to the requested covariate block(s).
          keep_cols <- c(if (length(intersect(included, numeric_vars))) unlist(lapply(intersect(included, numeric_vars), function(v) c(paste0("num_", make.names(v)), paste0("missing_", make.names(v)))), use.names = FALSE),
            unlist(lapply(intersect(included, categorical_vars), function(v) grep(paste0("^cat_", make.names(v), "_"), colnames(bio$train), value = TRUE)), use.names = FALSE))
          xtr <- cbind(Xall[ri, , drop = FALSE], bio$train[, keep_cols, drop = FALSE])
          xte <- cbind(Xall[ti, , drop = FALSE], bio$test[, keep_cols, drop = FALSE])
        }
        model_seed <- as.integer(cfg$random_seed) + as.integer(rep) * 100000L + as.integer(fold) * 1000L + match(pipe, PIPELINES) * 10L + match(vn, names(variants))
        fit <- fit_predict_multinom(xtr, y[ri], xte, cfg$ridge_decay, cfg$max_iterations, model_seed)
        ptrue <- fit$probability[cbind(seq_along(ti), match(as.character(y[ti]), classes))]
        d <- data.frame(specimen_id = ids[ti], population_true = as.character(y[ti]), population_predicted = as.character(fit$predicted),
          pipeline = pipe, model = vn, repetition = rep, fold = fold, group_id = as.character(meta[[groupcol]][ti]),
          probability_true_class = ptrue, stringsAsFactors = FALSE)
        d$correct <- d$population_true == d$population_predicted
        for (j in seq_along(classes)) d[[paste0("prob_", make.names(classes, unique = TRUE)[j])]] <- fit$probability[, classes[j]]
        pred_rows[[length(pred_rows) + 1L]] <- d
        bio_tracker$tick(detail = paste0("condition=", pipe, ", rep=", rep, ", fold=", fold, ", model=", vn))
      }
    }
  }
  bio_tracker$finish("biological sensitivity completed")
  pred <- do.call(rbind, pred_rows)
  write.csv(pred, file.path(outdir, "biological_model_oof_predictions.csv"), row.names = FALSE, na = "")
  metrics <- do.call(rbind, lapply(split(seq_len(nrow(pred)), interaction(pred$pipeline, pred$model, pred$repetition, drop = TRUE)), function(ix) {
    z <- pred[ix, , drop = FALSE]
    sc <- score_predictions(z$population_true, z$population_predicted, classes)
    data.frame(pipeline = z$pipeline[1], model = z$model[1], repetition = z$repetition[1], as.list(sc), stringsAsFactors = FALSE)
  }))
  write.csv(metrics, file.path(outdir, "biological_model_metrics_by_repetition.csv"), row.names = FALSE, na = "")
  means <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline + model, metrics, mean)
  sds <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline + model, metrics, stats::sd)
  names(sds)[3:5] <- paste0(names(sds)[3:5], "_sd_across_repetitions")
  write.csv(merge(means, sds, by = c("pipeline", "model")), file.path(outdir, "biological_model_summary.csv"), row.names = FALSE, na = "")
  # Paired, independent-group bootstrap for the primary comparison only.
  B <- as.integer(cfg$bootstrap_replicates); groups <- unique(as.character(meta[[groupcol]])); set.seed(as.integer(cfg$bootstrap_seed) + 1L)
  ci_rows <- list(); contrast_rows <- list()
  primary_pairs <- list(biology_increment = c("efd_plus_all_biology", "efd_only"))
  for (pipe in PIPELINES) for (metric in c("balanced_accuracy", "macro_f1")) {
    subm <- metrics[metrics$pipeline == pipe, , drop = FALSE]
    v <- function(model) mean(subm[subm$model == model, metric], na.rm = TRUE)
    estimate <- v(primary_pairs$biology_increment[1]) - v(primary_pairs$biology_increment[2])
    boot <- numeric(0)
    for (b in seq_len(B)) {
      draw <- sample(groups, length(groups), replace = TRUE)
      wg <- tabulate(match(draw, groups), nbins = length(groups)); names(wg) <- groups
      per_rep <- numeric(0); valid <- TRUE
      for (r in sort(unique(pred$repetition))) {
        a <- pred[pred$pipeline == pipe & pred$model == "efd_plus_all_biology" & pred$repetition == r, , drop = FALSE]
        z <- pred[pred$pipeline == pipe & pred$model == "efd_only" & pred$repetition == r, , drop = FALSE]
        wa <- wg[match(a$group_id, groups)]; wz <- wg[match(z$group_id, groups)]
        sa <- fast_weighted_scores(a$population_true, a$population_predicted, classes, wa)
        sz <- fast_weighted_scores(z$population_true, z$population_predicted, classes, wz)
        if (sa["classes_present"] < length(classes) || sz["classes_present"] < length(classes)) { valid <- FALSE; break }
        per_rep <- c(per_rep, sa[metric] - sz[metric])
      }
      if (valid && length(per_rep)) boot <- c(boot, mean(per_rep))
    }
    ci <- if (length(boot) >= 20L) stats::quantile(boot, c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
    ci_rows[[length(ci_rows) + 1L]] <- data.frame(pipeline = pipe, metric = metric, comparison = "EFD plus all configured biological covariates minus EFD only",
      paired_effect = estimate, ci_lower = ci[1], ci_upper = ci[2], bootstrap_valid = length(boot), bootstrap_requested = B,
      uncertainty = "paired independent-group bootstrap of fixed repeated-CV OOF predictions", stringsAsFactors = FALSE)
  }
  write.csv(do.call(rbind, ci_rows), file.path(outdir, "biology_increment_group_bootstrap.csv"), row.names = FALSE, na = "")
  # Conditional ablation estimates: full model minus model without one covariate.
  abl <- list()
  for (vname in names(variants)[grepl("^efd_plus_biology_minus_", names(variants))]) {
    reduced <- vname; cov_name <- sub("^efd_plus_biology_minus_", "", reduced)
    full <- metrics[metrics$model == "efd_plus_all_biology", ]; red <- metrics[metrics$model == reduced, ]
    for (pipe in PIPELINES) for (metric in c("balanced_accuracy", "macro_f1")) {
      f <- full[full$pipeline == pipe, ]; r <- red[red$pipeline == pipe, ]
      paired <- merge(f[, c("repetition", metric)], r[, c("repetition", metric)], by = "repetition", suffixes = c("_full", "_reduced"))
      abl[[length(abl) + 1L]] <- data.frame(pipeline = pipe, covariate_removed = cov_name, metric = metric,
        full_minus_reduced_mean = mean(paired[[paste0(metric, "_full")]] - paired[[paste0(metric, "_reduced")]], na.rm = TRUE),
        repetition_sd = stats::sd(paired[[paste0(metric, "_full")]] - paired[[paste0(metric, "_reduced")]], na.rm = TRUE),
        interpretation = "descriptive conditional ablation; correlated covariates can share predictive signal", stringsAsFactors = FALSE)
    }
  }
  if (length(abl)) write.csv(do.call(rbind, abl), file.path(outdir, "biological_covariate_ablation.csv"), row.names = FALSE, na = "")
  # Matched OOF changes by specimen and independent group; the same specimen is never counted as independent across pipelines/repetitions.
  a <- pred[pred$model == "efd_only", ]; b <- pred[pred$model == "efd_plus_all_biology", ]
  key <- c("specimen_id", "pipeline", "repetition")
  pair <- merge(a, b, by = key, suffixes = c("_efd", "_bio"))
  pair$prediction_changed <- pair$population_predicted_efd != pair$population_predicted_bio
  pair$correctness_change <- as.integer(pair$correct_bio) - as.integer(pair$correct_efd)
  pair$true_class_probability_change <- pair$probability_true_class_bio - pair$probability_true_class_efd
  pair$prediction_change_abs <- abs(pair$true_class_probability_change)
  specimen_summary <- aggregate(cbind(prediction_changed, correctness_change, true_class_probability_change, prediction_change_abs) ~ specimen_id + pipeline + group_id_efd,
    pair, function(x) mean(as.numeric(x), na.rm = TRUE))
  names(specimen_summary)[names(specimen_summary) == "group_id_efd"] <- "group_id"
  specimen_summary <- merge(specimen_summary, meta[, c(idcol, bio_vars), drop = FALSE], by.x = "specimen_id", by.y = idcol, all.x = TRUE, sort = FALSE)
  write.csv(specimen_summary, file.path(outdir, "specimen_level_classification_change.csv"), row.names = FALSE, na = "")
  group_summary <- aggregate(cbind(prediction_changed, correctness_change, true_class_probability_change) ~ group_id + pipeline,
    specimen_summary, function(x) mean(as.numeric(x), na.rm = TRUE))
  write.csv(group_summary, file.path(outdir, "independent_group_classification_change.csv"), row.names = FALSE, na = "")
  notes <- c("# Biological covariate sensitivity analysis", "",
    "This optional stage compares EFD-only geographic classification with EFD plus biological metadata using the exact same group-aware outer folds saved by the primary experiment. It also fits leave-one-covariate-out ablations when enabled. Numeric imputation, missing-value handling, categorical encoding, and feature standardization are learned from training folds only.",
    "A positive paired score difference indicates incremental predictive association under these held-out groups. It is not a causal effect: age, size, sex, maturity, year, geography, and sampling practice can be confounded. Individual ablations are conditional on correlated covariates and may understate shared information.",
    "Specimen-level files show which OOF predictions changed, probability shifts for the true class, and correctness changes; group-level summaries aggregate related observations. Do not count repeated predictions or preprocessing variants as independent specimens.",
    "Kruskal-Wallis and ordinary correlation tests are not used as the primary test of predictive contribution because they do not isolate covariate value conditional on EFD and can mishandle grouped dependence. They may be added as pre-specified exploratory, group-aware analyses after the sampling unit and biological coding are verified.",
    "Review `biology_increment_group_bootstrap.csv`, `biological_covariate_ablation.csv`, `specimen_level_classification_change.csv`, and `independent_group_classification_change.csv`. All conclusions are predictive and conditional on the chosen grouping, model, and data availability.")
  writeLines(notes, file.path(outdir, "biological_sensitivity_report.md"))
  message("Biological sensitivity complete; see results/sensitivity/.")
  invisible(list(predictions = pred, metrics = metrics, specimen_changes = specimen_summary, group_changes = group_summary))
}
