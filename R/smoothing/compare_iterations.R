# Project authors: Omar Ben Cherif and Khalid Oussar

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
  f1 <- ifelse(
    is.finite(precision + recall) & precision + recall > 0,
    2 * precision * recall / (precision + recall),
    0
  )
  c(
    balanced_accuracy = mean(recall, na.rm = TRUE),
    macro_f1 = mean(f1, na.rm = TRUE)
  )
}

compare_iterations <- function(
  pred,
  summary,
  groups,
  repetitions,
  classes,
  scale_modes,
  levels_n,
  bootstrap_seed,
  bootstrap_n
) {
  # Paired group bootstrap of the saved out-of-fold predictions. The same group
  # draw is used for every smoothing level, scale treatment, and CV repetition.
  set.seed(bootstrap_seed)
  group_levels <- unique(groups)
  pred_cache <- split(pred, paste(pred$repetition, pred$pipeline, sep = "::"))
  contrast_rows <- list()
  boot_distributions <- list()
  bi <- 0L
  for (mode in scale_modes) {
    for (n_iter in levels_n[-1L]) {
      alternative <- paste0("shapeR_n", n_iter, "_", mode)
      reference <- paste0("shapeR_n0_", mode)
      contrast <- paste0(alternative, "_vs_", reference)
      effect_point <- setNames(numeric(2L), c("balanced_accuracy", "macro_f1"))
      s_alt <- summary[summary$pipeline == alternative, ]
      s_ref <- summary[summary$pipeline == reference, ]
      effect_point[] <- c(
        s_alt$balanced_accuracy - s_ref$balanced_accuracy,
        s_alt$macro_f1 - s_ref$macro_f1
      )
      boot_mat <- matrix(
        NA_real_,
        nrow = bootstrap_n,
        ncol = 2L,
        dimnames = list(NULL, c("balanced_accuracy", "macro_f1"))
      )
      for (b in seq_len(bootstrap_n)) {
        draw <- sample(group_levels, length(group_levels), replace = TRUE)
        group_w <- table(factor(draw, levels = group_levels))
        names(group_w) <- group_levels
        delta_by_rep <- matrix(
          NA_real_,
          nrow = length(repetitions),
          ncol = 2L,
          dimnames = list(NULL, c("balanced_accuracy", "macro_f1"))
        )
        valid <- TRUE
        for (ri in seq_along(repetitions)) {
          r <- repetitions[ri]
          d0 <- pred_cache[[paste(r, reference, sep = "::")]]
          d1 <- pred_cache[[paste(r, alternative, sep = "::")]]
          s0 <- .fast_weighted_metrics(d0, group_w[d0$group_id], classes)
          s1 <- .fast_weighted_metrics(d1, group_w[d1$group_id], classes)
          if (any(!is.finite(c(s0, s1)))) {
            valid <- FALSE
            break
          }
          delta_by_rep[ri, ] <- s1 - s0
        }
        if (valid) boot_mat[b, ] <- colMeans(delta_by_rep)
      }
      for (met in colnames(boot_mat)) {
        vals <- boot_mat[, met]
        vals <- vals[is.finite(vals)]
        ci <- if (length(vals) >= 20L) {
          stats::quantile(vals, c(.025, .975), names = FALSE)
        } else {
          c(NA_real_, NA_real_)
        }
        bi <- bi + 1L
        contrast_rows[[bi]] <- data.frame(
          contrast = contrast,
          metric = met,
          paired_effect = effect_point[met],
          ci_lower = ci[1L],
          ci_upper = ci[2L],
          bootstrap_valid_replicates = length(vals),
          bootstrap_requested = bootstrap_n,
          uncertainty_method = "paired independent-group bootstrap of saved out-of-fold predictions",
          limitation = "Conditional on these fitted predictions; does not include retraining variability",
          stringsAsFactors = FALSE
        )
        boot_distributions[[paste(contrast, met, sep = "::")]] <- data.frame(
          contrast = contrast,
          metric = met,
          replicate = seq_along(vals),
          effect = vals
        )
      }
    }
  }
  comparisons <- do.call(rbind, contrast_rows)
  bootstrap_effects <- do.call(rbind, boot_distributions)
  list(comparisons = comparisons, draws = bootstrap_effects)
}
