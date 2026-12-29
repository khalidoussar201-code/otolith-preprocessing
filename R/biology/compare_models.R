# Project authors: Omar Ben Cherif and Khalid Oussar

fast_weighted_scores <- function(
  truth,
  predicted,
  classes,
  weights = rep(1, length(truth))
) {
  it <- match(as.character(truth), classes)
  ip <- match(as.character(predicted), classes)
  ok <- !is.na(it) & !is.na(ip) & is.finite(weights) & weights > 0
  k <- length(classes)
  cm <- stats::xtabs(
    weights[ok] ~ factor(it[ok], levels = seq_len(k)) +
      factor(ip[ok], levels = seq_len(k))
  )
  dimnames(cm) <- list(classes, classes)
  support <- rowSums(cm)
  rec <- ifelse(support > 0, diag(cm) / pmax(support, 1), NA_real_)
  predicted_n <- colSums(cm)
  prec <- ifelse(predicted_n > 0, diag(cm) / pmax(predicted_n, 1), 0)
  f1 <- ifelse(
    is.finite(prec + rec) & (prec + rec) > 0,
    2 * prec * rec / (prec + rec),
    0
  )
  c(
    balanced_accuracy = if (any(support > 0)) {
      mean(rec[support > 0])
    } else {
      NA_real_
    },
    macro_f1 = mean(f1),
    accuracy = sum(diag(cm)) / max(sum(cm), 1),
    classes_present = sum(support > 0)
  )
}

write_biological_comparisons <- function(
  pred,
  metrics,
  groups,
  classes,
  variants,
  cfg,
  outdir
) {
  # Paired, independent-group bootstrap for the primary comparison only.
  B <- as.integer(cfg$bootstrap_replicates)
  set.seed(as.integer(cfg$bootstrap_seed) + 1L)
  ci_rows <- list()
  contrast_rows <- list()
  primary_pairs <- list(
    biology_increment = c("efd_plus_all_biology", "efd_only")
  )
  for (pipe in PIPELINES) {
    for (metric in c("balanced_accuracy", "macro_f1")) {
      subm <- metrics[metrics$pipeline == pipe, , drop = FALSE]
      v <- function(model) mean(subm[subm$model == model, metric], na.rm = TRUE)
      estimate <- v(primary_pairs$biology_increment[1]) -
        v(primary_pairs$biology_increment[2])
      boot <- numeric(0)
      for (b in seq_len(B)) {
        draw <- sample(groups, length(groups), replace = TRUE)
        wg <- tabulate(match(draw, groups), nbins = length(groups))
        names(wg) <- groups
        per_rep <- numeric(0)
        valid <- TRUE
        for (r in sort(unique(pred$repetition))) {
          a <- pred[
            pred$pipeline == pipe &
              pred$model == "efd_plus_all_biology" &
              pred$repetition == r,
            ,
            drop = FALSE
          ]
          z <- pred[
            pred$pipeline == pipe &
              pred$model == "efd_only" &
              pred$repetition == r,
            ,
            drop = FALSE
          ]
          wa <- wg[match(a$group_id, groups)]
          wz <- wg[match(z$group_id, groups)]
          sa <- fast_weighted_scores(
            a$population_true,
            a$population_predicted,
            classes,
            wa
          )
          sz <- fast_weighted_scores(
            z$population_true,
            z$population_predicted,
            classes,
            wz
          )
          if (
            sa["classes_present"] < length(classes) ||
              sz["classes_present"] < length(classes)
          ) {
            valid <- FALSE
            break
          }
          per_rep <- c(per_rep, sa[metric] - sz[metric])
        }
        if (valid && length(per_rep)) boot <- c(boot, mean(per_rep))
      }
      ci <- if (length(boot) >= 20L) {
        stats::quantile(boot, c(.025, .975), names = FALSE)
      } else {
        c(NA_real_, NA_real_)
      }
      ci_rows[[length(ci_rows) + 1L]] <- data.frame(
        pipeline = pipe,
        metric = metric,
        comparison = "EFD plus all configured biological covariates minus EFD only",
        paired_effect = estimate,
        ci_lower = ci[1],
        ci_upper = ci[2],
        bootstrap_valid = length(boot),
        bootstrap_requested = B,
        uncertainty = "paired independent-group bootstrap of fixed repeated-CV OOF predictions",
        stringsAsFactors = FALSE
      )
    }
  }
  write.csv(
    do.call(rbind, ci_rows),
    file.path(outdir, "biology_increment_group_bootstrap.csv"),
    row.names = FALSE,
    na = ""
  )
  # Conditional ablation estimates: full model minus model without one covariate.
  abl <- list()
  for (vname in names(variants)[grepl(
    "^efd_plus_biology_minus_",
    names(variants)
  )]) {
    reduced <- vname
    cov_name <- sub("^efd_plus_biology_minus_", "", reduced)
    full <- metrics[metrics$model == "efd_plus_all_biology", ]
    red <- metrics[metrics$model == reduced, ]
    for (pipe in PIPELINES) {
      for (metric in c("balanced_accuracy", "macro_f1")) {
        f <- full[full$pipeline == pipe, ]
        r <- red[red$pipeline == pipe, ]
        paired <- merge(
          f[, c("repetition", metric)],
          r[, c("repetition", metric)],
          by = "repetition",
          suffixes = c("_full", "_reduced")
        )
        abl[[length(abl) + 1L]] <- data.frame(
          pipeline = pipe,
          covariate_removed = cov_name,
          metric = metric,
          full_minus_reduced_mean = mean(
            paired[[paste0(metric, "_full")]] -
              paired[[paste0(metric, "_reduced")]],
            na.rm = TRUE
          ),
          repetition_sd = stats::sd(
            paired[[paste0(metric, "_full")]] -
              paired[[paste0(metric, "_reduced")]],
            na.rm = TRUE
          ),
          interpretation = "descriptive conditional ablation; correlated covariates can share predictive signal",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(abl)) {
    write.csv(
      do.call(rbind, abl),
      file.path(outdir, "biological_covariate_ablation.csv"),
      row.names = FALSE,
      na = ""
    )
  }
}
