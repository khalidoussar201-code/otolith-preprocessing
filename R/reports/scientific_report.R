# Project authors: Omar Ben Cherif and Khalid Oussar

write_scientific_report <- function(
  root,
  cfg,
  manifest,
  qc,
  class_out,
  exclusions,
  calibrated,
  unit_label
) {
  classes <- sort(unique(as.character(manifest[[cfg$population_col]])))
  class_n <- table(factor(
    as.character(manifest[[cfg$population_col]]),
    levels = classes
  ))
  score_lines <- apply(class_out$summary, 1, function(z) {
    sprintf(
      "- `%s`: mean balanced accuracy %.4f (repeat SD %.4f); mean macro-F1 %.4f.",
      z[["pipeline"]],
      as.numeric(z[["balanced_accuracy"]]),
      as.numeric(z[["balanced_accuracy_sd_across_repetitions"]]),
      as.numeric(z[["macro_f1"]])
    )
  })
  comp_lines <- apply(class_out$comparisons, 1, function(z) {
    sprintf(
      "- %s, %s: paired effect %.4f (95%% group-bootstrap interval %.4f to %.4f; %s valid bootstrap replicates).",
      z[["contrast"]],
      z[["metric"]],
      as.numeric(z[["paired_effect"]]),
      as.numeric(z[["ci_lower"]]),
      as.numeric(z[["ci_upper"]]),
      z[["bootstrap_valid_replicates"]]
    )
  })
  content <- c(
    "# Preprocessing experiment report",
    "",
    software_credit,
    "",
    "## A. Dataset and processing audit",
    "",
    sprintf(
      "Eligible specimens retained for analysis: %d. Populations: %s.",
      nrow(manifest),
      paste(names(class_n), as.integer(class_n), sep = "=", collapse = "; ")
    ),
    sprintf(
      "Rows recorded in the exclusion log: %d. Geometry unit: %s.",
      nrow(exclusions),
      unit_label
    ),
    if (calibrated) {
      "All eligible rows had a valid calibration in one common physical unit; coordinates were calibrated before geometry calculations."
    } else {
      "Scale-retaining coordinates are in pixels because complete, common-unit calibration was not available; pixel scale is not interpreted as biological otolith size."
    },
    "All four conditions use the same `raw_contours` files (post-component selection/accepted mask repair, pre-feature-smoothing).",
    "",
    "## B. Preprocessing definitions",
    "",
    sprintf(
      "Contours were equal-perimeter resampled to %d points. Fixed EFD harmonic count: %d. New smoother: periodic moving average, radius %d, %d pass(es). Shape-only conditions divide by centered RMS radius; retained-scale conditions do not divide by a size statistic.",
      cfg$point_count,
      cfg$harmonics,
      cfg$smoothing_radius,
      cfg$smoothing_passes
    ),
    "All conditions share deterministic principal-axis orientation and start-point conventions; near-circular and sign-ambiguous cases are flagged. The EFD calculation is the same segment-length-weighted polygon Fourier implementation for every condition.",
    "",
    "## C. Contour validation",
    "",
    sprintf(
      "QC rows: %d. Self-intersection was checked on the retained-scale baseline and its smoothed counterpart; uniform rotation, reversal, and scaling do not change crossing topology. No independent manual boundary annotations were supplied, so segmentation accuracy was not estimated.",
      nrow(qc)
    ),
    "See `quality_control/contour_quality_control.csv`, `contour_validation_summary.csv`, and the contour-only overlay PDF. Original-image overlays are not possible unless image files are included in the manifest.",
    "",
    "## D. Morphometric effects",
    "",
    "Per-specimen area, perimeter, bounding box, aspect ratio, RMS radius, and pointwise displacement are in `quality_control/contour_quality_control.csv`. The scale-only conditions are expected by construction to have RMS radius 1; scale-retaining conditions preserve the observed (calibrated or pixel) RMS radius. This report describes transformations, not biological causation.",
    "",
    "## E. Geographic classification",
    "",
    sprintf(
      "Primary model: regularized multinomial logistic regression (`nnet::multinom`, decay=%s); predictors were standardized using training folds only. Requested %d folds and %d repetitions; any fold-count reduction is recorded in `fold_assignments.csv`.",
      cfg$ridge_decay,
      cfg$requested_folds,
      cfg$repetitions
    ),
    "The explicit `group_id` column controlled grouped folds. Fold assignments were shared across the four conditions; all observations lacking a successful contour in any condition were excluded jointly and logged.",
    score_lines,
    "",
    "## F. Paired statistical comparisons",
    "",
    comp_lines,
    "Intervals resample independent groups while preserving paired pipeline predictions. They quantify uncertainty conditional on the fixed repeated-CV out-of-fold predictions; they do not represent variation from retraining across new samples. Repeated-CV variability is separately reported in the metrics table. No conventional t-test over overlapping folds was used.",
    "",
    "## G. Biological and sampling sensitivity analyses",
    "",
    "Biological-covariate models and alternative segmentation/point-density sensitivity analyses were not implemented in this run. They require a prespecified scientific model, adequate metadata, and preferably image-level reference masks; no covariate effect is inferred from non-evaluation.",
    "",
    "## H. Reproducibility",
    "",
    sprintf(
      "Random seeds: CV %s; bootstrap %s. Configuration: `config/analysis_config.yml`. Package versions and `sessionInfo()` are in `reproducibility/`.",
      cfg$random_seed,
      cfg$bootstrap_seed
    ),
    "## I. Limitations",
    "",
    "No independent manual contours or masks are assumed. Image segmentation quality, incomplete pixel calibration, grouping adequacy, class imbalance, repeated fish/otolith linkage, biological confounding, and the finite number of independent groups constrain interpretation. Group-bootstrap intervals are conditional on the fitted predictions. The source's extraction algorithm and its repair choices are held fixed; this experiment cannot attribute effects to alternative thresholding or segmentation.",
    "",
    "## J. Manuscript-ready results summary",
    "",
    sprintf(
      "In %d specimens from %d geographic classes with a complete contour in all four preprocessing conditions, we compared fixed-harmonic elliptic Fourier descriptors under two levels of contour smoothing and two levels of global geometric scale treatment using matched repeated grouped cross-validation. The observed estimates and paired intervals are listed above. These results quantify sensitivity of the chosen contour descriptors and predictive performance under the specified sampling design; they do not alone establish biological mechanisms or definitive geographic stock boundaries.",
      length(unique(manifest[[cfg$specimen_id_col]])),
      length(classes)
    ),
    ""
  )
  writeLines(
    unlist(content),
    file.path(root, cfg$output_dir, "scientific_report.md")
  )
}
