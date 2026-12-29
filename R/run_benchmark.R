# Project authors: Omar Ben Cherif and Khalid Oussar

PIPELINES <- c(
  "baseline_scale_retained",
  "smoothed_scale_retained",
  "shape_only",
  "smoothed_shape_only"
)

run_experiment <- function(cfg, root, parallel_info = NULL) {
  dirs <- make_dirs(file.path(root, cfg$output_dir))
  if (!is.null(parallel_info)) {
    write_parallel_run_info(
      file.path(dirs["reproducibility"], "parallel_run_info.csv"),
      cfg,
      parallel_info
    )
  }
  manifest_path <- resolve_path(cfg$input_manifest, root)
  if (!file.exists(manifest_path)) {
    stop(
      "Study manifest not found: ",
      manifest_path,
      ". No real-data analysis was run; follow the manifest schema in README.md."
    )
  }
  manifest <- read_manifest(manifest_path, cfg)
  manifest_count <- nrow(manifest)
  required_fields <- c(
    cfg$specimen_id_col,
    cfg$population_col,
    cfg$group_id_col,
    cfg$contour_path_col
  )
  missing <- setdiff(required_fields, names(manifest))
  if (length(missing)) {
    stop("Manifest missing required columns: ", paste(missing, collapse = ", "))
  }
  if (
    anyNA(manifest[[cfg$specimen_id_col]]) ||
      any(!nzchar(as.character(manifest[[cfg$specimen_id_col]])))
  ) {
    stop("specimen_id must be non-missing")
  }
  if (anyDuplicated(tolower(manifest[[cfg$specimen_id_col]]))) {
    stop("specimen_id must be unique; resolve/review duplicates explicitly")
  }
  if (
    anyNA(manifest[[cfg$population_col]]) ||
      any(!nzchar(as.character(manifest[[cfg$population_col]])))
  ) {
    stop("population labels must be explicit and non-missing")
  }
  if (
    anyNA(manifest[[cfg$group_id_col]]) ||
      any(!nzchar(as.character(manifest[[cfg$group_id_col]])))
  ) {
    stop(
      "group_id must be supplied from actual sampling linkage; it is not inferred"
    )
  }
  manifest[[cfg$contour_path_col]] <- vapply(
    as.character(manifest[[cfg$contour_path_col]]),
    resolve_path,
    character(1),
    root = root
  )
  manifest$contour_exists <- file.exists(manifest[[cfg$contour_path_col]])
  available_count <- sum(manifest$contour_exists)
  notfound <- which(!manifest$contour_exists)
  exclusions <- if (length(notfound)) {
    data.frame(
      specimen_id = manifest[[cfg$specimen_id_col]][notfound],
      stage = "manifest_ingestion",
      reason = "contour_path_missing",
      reason_type = "technical",
      stringsAsFactors = FALSE
    )
  } else {
    data.frame()
  }
  manifest <- manifest[manifest$contour_exists, , drop = FALSE]
  if (!nrow(manifest)) {
    stop("No manifest contour paths exist; no specimen can be processed")
  }
  # Pilot is a deterministic limit, not an eligibility filter for a production run.
  if (isTRUE(cfg$pilot_mode)) {
    set.seed(cfg$random_seed)
    groups <- split(seq_len(nrow(manifest)), manifest[[cfg$population_col]])
    keep <- unlist(lapply(groups, function(ix) {
      ix[sample.int(
        length(ix),
        min(length(ix), as.integer(cfg$pilot_max_per_population))
      )]
    }))
    manifest <- manifest[sort(keep), , drop = FALSE]
  }
  # Use physical calibration only if every current row has finite positive scales and one unit.
  calibration_fields <- c(
    cfg$pixel_size_x_col,
    cfg$pixel_size_y_col,
    cfg$calibration_unit_col
  )
  calibration <- manifest_calibration(manifest, cfg)
  calibrated <- calibration$enabled
  unit_label <- calibration$unit
  if (!calibrated) {
    warning(
      "Incomplete or inconsistent calibration: retaining pixel coordinates for every specimen; do not interpret pixel size as biological size"
    )
  }
  # Duplicate file-content checks are recorded, never used to silently remove rows.
  hashes <- vapply(
    manifest[[cfg$contour_path_col]],
    function(p) unname(tools::md5sum(p)),
    character(1)
  )
  dup <- which(duplicated(hashes) | duplicated(hashes, fromLast = TRUE))
  duplicate_table <- if (length(dup)) {
    data.frame(
      specimen_id = manifest[[cfg$specimen_id_col]][dup],
      contour_path = manifest[[cfg$contour_path_col]][dup],
      content_md5 = hashes[dup],
      status = "duplicate_content_review",
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      status = "no duplicate contour-file content detected",
      stringsAsFactors = FALSE
    )
  }
  write_csv(
    duplicate_table,
    file.path(dirs["data_quality"], "duplicate_records.csv")
  )
  # Process common data; a failure in any condition excludes that specimen from every condition.
  features <- build_specimen_results(manifest, cfg, root, calibrated)
  if (nrow(features$failures)) {
    exclusions <- rbind(
      exclusions,
      data.frame(
        specimen_id = features$failures$specimen_id,
        stage = features$failures$stage,
        reason = features$failures$reason,
        reason_type = "technical",
        stringsAsFactors = FALSE
      )
    )
    failed <- features$failures$specimen_id
    manifest <- manifest[
      !manifest[[cfg$specimen_id_col]] %in% failed,
      ,
      drop = FALSE
    ]
    features$contours <- features$contours[
      !features$contours$specimen_id %in% failed,
      ,
      drop = FALSE
    ]
    features$qc <- features$qc[
      !features$qc$specimen_id %in% failed,
      ,
      drop = FALSE
    ]
    features$efd_wide <- features$efd_wide[
      !features$efd_wide$specimen_id %in% failed,
      ,
      drop = FALSE
    ]
    features$efd_long <- features$efd_long[
      !features$efd_long$specimen_id %in% failed,
      ,
      drop = FALSE
    ]
  }
  if (nrow(exclusions) == 0L) {
    exclusions <- data.frame(
      specimen_id = character(),
      stage = character(),
      reason = character(),
      reason_type = character()
    )
  }
  write_csv(exclusions, file.path(dirs["data_quality"], "exclusion_log.csv"))
  write_csv(
    features$failures,
    file.path(dirs["quality_control"], "contour_processing_failures.csv")
  )
  if (!nrow(manifest)) {
    stop(
      "No specimen has valid contours in all four conditions; see exclusions/failures"
    )
  }
  write_contour_outputs(features, dirs)
  # Metadata and local inventory outputs are computed only from actual manifest records.
  write_csv(
    manifest,
    file.path(dirs["data_quality"], "master_specimen_metadata.csv")
  )
  inventory <- data.frame(
    item = c(
      "manifest_rows",
      "contours_available",
      "eligible_after_processing",
      "populations",
      "independent_groups",
      "calibration_status"
    ),
    value = c(
      manifest_count,
      available_count,
      nrow(manifest),
      length(unique(manifest[[cfg$population_col]])),
      length(unique(manifest[[cfg$group_id_col]])),
      if (calibrated) paste0("calibrated ", unit_label) else "pixel coordinates"
    ),
    stringsAsFactors = FALSE
  )
  write_csv(inventory, file.path(dirs["data_quality"], "dataset_inventory.csv"))
  metadata_fields <- unique(c(
    required_fields,
    unlist(cfg$optional_metadata_cols),
    calibration_fields
  ))
  completeness <- data.frame(
    field = metadata_fields,
    present = metadata_fields %in% names(manifest),
    n_nonmissing = vapply(
      metadata_fields,
      function(f) {
        if (f %in% names(manifest)) {
          sum(!is.na(manifest[[f]]) & nzchar(as.character(manifest[[f]])))
        } else {
          0L
        }
      },
      integer(1)
    ),
    n_records = nrow(manifest),
    stringsAsFactors = FALSE
  )
  completeness$completeness <- completeness$n_nonmissing /
    pmax(completeness$n_records, 1L)
  write_csv(
    completeness,
    file.path(dirs["data_quality"], "metadata_completeness.csv")
  )
  # Classification uses full eligible rows with complete group labels, same folds for all pipelines.
  efd_w <- features$efd_wide
  classification <- run_classification(manifest, efd_w, cfg, dirs)
  write_classification_outputs(classification, dirs)
  plot_geometry_qc(features$qc, dirs["figures"])
  write_classification_figures(classification, dirs["figures"])
  if (isTRUE(cfg$write_contour_overlay_pdf)) {
    write_contour_overlay_pdf(
      features$contours,
      manifest,
      cfg,
      file.path(dirs["quality_control"], "contour_overlay_examples.pdf")
    )
  }
  write_interpretation_notes(dirs)
  write_scientific_report(
    root,
    cfg,
    manifest,
    features$qc,
    classification,
    exclusions,
    calibrated,
    unit_label
  )
  invisible(list(
    manifest = manifest,
    results = features,
    classification = classification
  ))
}
