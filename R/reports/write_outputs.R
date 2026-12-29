# Project authors: Omar Ben Cherif and Khalid Oussar

write_contour_outputs <- function(out, dirs) {
  # Outputs: long contour coordinates, four per-condition exports, geometry QC, EFDs.
  write_csv(
    out$contours,
    file.path(dirs["contours"], "processed_contours_long.csv")
  )
  for (p in PIPELINES) {
    write_csv(
      out$contours[out$contours$pipeline == p, , drop = FALSE],
      file.path(dirs["contours"], paste0(p, ".csv"))
    )
  }
  write_csv(
    out$qc,
    file.path(dirs["quality_control"], "contour_quality_control.csv")
  )
  val_summary <- aggregate(
    cbind(
      area_change_vs_baseline,
      perimeter_change_vs_baseline,
      mean_point_displacement_vs_baseline,
      max_point_displacement_vs_baseline
    ) ~ pipeline,
    data = out$qc,
    FUN = function(x) {
      c(
        mean = mean(x, na.rm = TRUE),
        median = median(x, na.rm = TRUE),
        q95 = unname(quantile(x, .95, na.rm = TRUE))
      )
    }
  )
  write_csv(
    val_summary,
    file.path(dirs["quality_control"], "contour_validation_summary.csv")
  )
  write_csv(
    out$efd_long,
    file.path(dirs["descriptors"], "efd_descriptors_long.csv")
  )
  write_csv(
    out$efd_wide,
    file.path(dirs["descriptors"], "efd_descriptors_wide.csv")
  )
  write_csv(
    out$qc[, c(
      "specimen_id",
      "pipeline",
      "n_points",
      "original_rms_radius",
      "achieved_rms_radius",
      "normalized_scale_check",
      "pca_axis_ratio",
      "pca_sign_ambiguous",
      "self_intersection_checked",
      "self_intersection"
    )],
    file.path(dirs["descriptors"], "efd_descriptor_validation.csv")
  )
}

write_classification_outputs <- function(cls, dirs) {
  write_csv(
    cls$predictions,
    file.path(dirs["classification"], "out_of_fold_predictions.csv")
  )
  write_csv(
    cls$folds,
    file.path(dirs["classification"], "fold_assignments.csv")
  )
  write_csv(
    cls$metrics,
    file.path(dirs["classification"], "classification_metrics_by_pipeline.csv")
  )
  write_csv(
    cls$comparisons,
    file.path(dirs["classification"], "paired_pipeline_comparisons.csv")
  )
  write_csv(
    cls$class_specific,
    file.path(dirs["classification"], "class_specific_performance.csv")
  )
  write_csv(
    cls$confusion,
    file.path(dirs["classification"], "confusion_matrices.csv")
  )
  write_csv(
    cls$comparisons,
    file.path(dirs["classification"], "classification_uncertainty.csv")
  )
}

write_interpretation_notes <- function(dirs) {
  # No source images or manual annotations are assumed.
  writeLines(
    c(
      software_credit,
      "",
      "No independent manually traced reference contours or masks were supplied.",
      "Contour overlays compare the baseline and smoothed contour geometry only; original-image overlays require source images.",
      "Review a stratified sample by population and image quality before making biological claims."
    ),
    file.path(dirs["quality_control"], "manual_validation_plan.md")
  )
  writeLines(
    c(
      software_credit,
      "",
      "Biological-covariate models were not run automatically. Predefine whether they are predictive adjustment or conditional-association analyses, then add verified covariates and use the same group-aware folds.",
      "Alternative segmentation and point-density sensitivity analyses are not part of the primary four-condition factorial design."
    ),
    file.path(dirs["sensitivity"], "sensitivity_status.md")
  )
  writeLines(
    c(
      software_credit,
      "",
      "Do not interpret a higher single-run balanced accuracy as scientific superiority.",
      "The paired group bootstrap is conditional on fitted OOF predictions; repeated-CV SD is shown separately.",
      "Intervals with fewer than 20 valid bootstrap draws are marked NA."
    ),
    file.path(dirs["classification"], "statistical_analysis_notes.md")
  )
}
