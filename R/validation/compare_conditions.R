# Project authors: Omar Ben Cherif and Khalid Oussar

# Resample independent groups while keeping predictions paired across conditions.
compare_conditions <- function(pred, summary, classes, cfg) {
  # Cluster bootstrap, retaining all repeated-CV predictions and their pairing.
  groups <- unique(pred$group_id)
  B <- as.integer(cfg$bootstrap_replicates)
  set.seed(as.integer(cfg$bootstrap_seed))
  boot_rows <- list()
  contrasts <- list(
    smoothing_when_scale_retained = c(
      "smoothed_scale_retained",
      "baseline_scale_retained"
    ),
    scale_removal_without_smoothing = c(
      "shape_only",
      "baseline_scale_retained"
    ),
    smoothing_after_scale_removal = c("smoothed_shape_only", "shape_only"),
    scale_removal_when_smoothed = c(
      "smoothed_shape_only",
      "smoothed_scale_retained"
    )
  )
  for (b in seq_len(B)) {
    draw <- sample(groups, length(groups), replace = TRUE)
    w <- table(factor(draw, levels = groups))
    if (any(w == 0)) {
      # ordinary cluster bootstrap permits omitted groups
      names(w) <- groups
    }
    stat <- matrix(
      NA_real_,
      nrow = length(PIPELINES),
      ncol = 2L,
      dimnames = list(PIPELINES, c("balanced_accuracy", "macro_f1"))
    )
    rep_stats <- array(
      NA_real_,
      dim = c(as.integer(cfg$repetitions), length(PIPELINES), 2L),
      dimnames = list(NULL, PIPELINES, c("balanced_accuracy", "macro_f1"))
    )
    valid <- TRUE
    for (r in seq_len(as.integer(cfg$repetitions))) {
      for (p in PIPELINES) {
        d <- pred[pred$repetition == r & pred$pipeline == p, ]
        weights <- as.numeric(w[match(d$group_id, groups)])
        sc <- score_predictions(
          d$population_true,
          d$population_predicted,
          classes,
          weights
        )
        rep_stats[r, p, ] <- sc[c("balanced_accuracy", "macro_f1")]
        if (
          any(!is.finite(rep_stats[r, p, ])) ||
            sc["classes_present"] < length(classes)
        ) {
          valid <- FALSE
        }
      }
    }
    if (!valid) {
      next
    }
    stat <- apply(rep_stats, c(2, 3), mean)
    for (contrast in names(contrasts)) {
      for (metric in c("balanced_accuracy", "macro_f1")) {
        effect <- if (contrast == "smoothing_by_scale_interaction") {
          NA_real_
        } else {
          stat[contrasts[[contrast]][1L], metric] -
            stat[contrasts[[contrast]][2L], metric]
        }
        boot_rows[[length(boot_rows) + 1L]] <- data.frame(
          replicate = b,
          contrast = contrast,
          metric = metric,
          effect = effect
        )
      }
    }
    for (metric in c("balanced_accuracy", "macro_f1")) {
      interaction <- (stat["smoothed_shape_only", metric] -
        stat["shape_only", metric]) -
        (stat["smoothed_scale_retained", metric] -
          stat["baseline_scale_retained", metric])
      boot_rows[[length(boot_rows) + 1L]] <- data.frame(
        replicate = b,
        contrast = "smoothing_by_scale_interaction",
        metric = metric,
        effect = interaction
      )
    }
  }
  boot <- if (length(boot_rows)) do.call(rbind, boot_rows) else data.frame()
  # Point estimates from averages over the repeated, matched outer predictions.
  est <- setNames(summary$balanced_accuracy, summary$pipeline)
  f1est <- setNames(summary$macro_f1, summary$pipeline)
  comp_rows <- list()
  contrast_list <- c(
    contrasts,
    list(smoothing_by_scale_interaction = c("interaction", "interaction"))
  )
  for (co in names(contrast_list)) {
    for (met in c("balanced_accuracy", "macro_f1")) {
      if (co == "smoothing_by_scale_interaction") {
        estimate <- if (met == "balanced_accuracy") {
          (est["smoothed_shape_only"] - est["shape_only"]) -
            (est["smoothed_scale_retained"] - est["baseline_scale_retained"])
        } else {
          (f1est["smoothed_shape_only"] - f1est["shape_only"]) -
            (f1est["smoothed_scale_retained"] -
              f1est["baseline_scale_retained"])
        }
        base_est <- if (met == "balanced_accuracy") {
          est["smoothed_scale_retained"] - est["baseline_scale_retained"]
        } else {
          f1est["smoothed_scale_retained"] - f1est["baseline_scale_retained"]
        }
        alt_est <- if (met == "balanced_accuracy") {
          est["smoothed_shape_only"] - est["shape_only"]
        } else {
          f1est["smoothed_shape_only"] - f1est["shape_only"]
        }
      } else {
        base_nm <- contrast_list[[co]][2L]
        alt_nm <- contrast_list[[co]][1L]
        vv <- if (met == "balanced_accuracy") est else f1est
        base_est <- vv[base_nm]
        alt_est <- vv[alt_nm]
        estimate <- alt_est - base_est
      }
      bd <- boot[boot$contrast == co & boot$metric == met, "effect"]
      ci <- if (length(bd) >= 20L) {
        stats::quantile(bd, c(.025, .975), na.rm = TRUE, names = FALSE)
      } else {
        c(NA_real_, NA_real_)
      }
      comp_rows[[length(comp_rows) + 1L]] <- data.frame(
        contrast = co,
        metric = met,
        baseline_or_reference_estimate = as.numeric(base_est),
        alternative_or_comparison_estimate = as.numeric(alt_est),
        paired_effect = as.numeric(estimate),
        ci_lower = ci[1L],
        ci_upper = ci[2L],
        uncertainty_method = "paired independent-group bootstrap of held-out predictions; percentile 95% interval",
        bootstrap_valid_replicates = length(bd),
        bootstrap_requested = B,
        limitation = "Conditional on fitted repeated-CV out-of-fold predictions; does not include full retraining variability",
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, comp_rows)
}
