# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# Single-image processing
# -----------------------------------------------------------------------------
empty_qc_row <- function(file, population, message = "") {
  data.frame(
    file = file, population = population, status = "rejected", message = message,
    confidence = NA_real_, selected_stage = NA_character_, selected_method = NA_character_,
    selected_threshold = NA_real_, selected_local_offset = NA_real_, n_candidates = 0L,
    stringsAsFactors = FALSE
  )
}

process_one <- function(img_path, population, pop_output_folder, cfg) {
  id <- tools::file_path_sans_ext(basename(img_path))
  dirs <- make_output_dirs(pop_output_folder)
  if (!is.list(dirs) || !all(c(
    "csv_raw_contours", "csv_selected_contours", "csv_normalized_contours",
    "csv_candidate_summaries", "csv_diagnostics", "csv_efd",
    "png_selected_masks", "png_qc_previews", "png_normalized_previews"
  ) %in% names(dirs))) {
    stop("Internal error: output directories were not initialized as a named list.")
  }
  timing <- list(total_start = now_seconds())

  tryCatch({
    timing$read_start <- now_seconds()
    image <- EBImage::readImage(img_path)
    gray <- EBImage::channel(image, "gray")
    nr <- nrow(gray)
    nc <- ncol(gray)
    roi_info <- make_roi(nr, nc, cfg$roi_margin)
    object_support <- make_object_support(gray, roi_info, cfg)
    timing$read_seconds <- now_seconds() - timing$read_start

    # Stage 1: global candidates. The q70 candidate becomes the core anchor for
    # q50/q60/Otsu candidates, preventing outward growth onto unrelated debris.
    timing$global_start <- now_seconds()
    thresholds <- setNames(lapply(cfg$fast_threshold_methods, function(m) threshold_value(gray, m)), cfg$fast_threshold_methods)
    candidates <- list()
    core_mask <- NULL
    core_threshold <- thresholds[[cfg$core_threshold_method]]
    core_candidate <- construct_candidate(
      make_global_mask(gray, core_threshold, roi_info$mask), gray, roi_info, cfg,
      method = cfg$core_threshold_method, threshold = core_threshold, stage = "global_core",
      object_support = object_support
    )
    if (!is.null(core_candidate)) {
      core_mask <- core_candidate$mask
      candidates[[length(candidates) + 1L]] <- core_candidate
    }

    for (method in cfg$fast_threshold_methods) {
      if (identical(method, cfg$core_threshold_method)) next
      threshold <- thresholds[[method]]
      candidate <- construct_candidate(
        make_global_mask(gray, threshold, roi_info$mask), gray, roi_info, cfg,
        method = method, threshold = threshold, stage = "global", core_mask = core_mask,
        object_support = object_support
      )
      if (!is.null(candidate)) candidates[[length(candidates) + 1L]] <- candidate
    }
    timing$global_seconds <- now_seconds() - timing$global_start

    provisional_scores <- if (length(candidates)) vapply(candidates, function(z) z$candidate_score, numeric(1)) else numeric()
    provisional_best <- if (length(provisional_scores)) max(provisional_scores) else -Inf
    provisional_second <- if (length(provisional_scores) > 1L) sort(provisional_scores, decreasing = TRUE)[2] else 0
    provisional_confidence <- if (is.finite(provisional_best)) {
      clamp(0.80 * provisional_best + 0.20 * max(provisional_best - provisional_second, 0))
    } else {
      0
    }

    # Stage 2: adaptive local fallback only for absent/uncertain global output.
    timing$local_seconds <- 0
    used_local_fallback <- FALSE
    if (isTRUE(cfg$use_local_fallback) && provisional_confidence < cfg$fallback_confidence) {
      used_local_fallback <- TRUE
      timing$local_start <- now_seconds()
      for (offset in cfg$local_offsets) {
        local_candidate <- construct_candidate(
          make_local_mask(gray, cfg$local_window, offset, roi_info$mask), gray, roi_info, cfg,
          method = "adaptive_local", stage = "local_fallback", local_offset = offset,
          core_mask = core_mask, object_support = object_support
        )
        if (!is.null(local_candidate)) candidates[[length(candidates) + 1L]] <- local_candidate
      }
      timing$local_seconds <- now_seconds() - timing$local_start
    }

    if (!length(candidates)) stop("No valid non-edge bright-foreground component found.")

    candidate_scores <- vapply(candidates, function(z) z$candidate_score, numeric(1))
    best_index <- which.max(candidate_scores)
    best <- candidates[[best_index]]

    # Targeted optional watershed is only used on a likely merged candidate and
    # is retained only if it returns a valid contour. It never runs by default.
    split_candidate <- maybe_watershed_split(best, core_mask, gray, roi_info, cfg)
    if (!is.null(split_candidate) && split_candidate$candidate_score > best$candidate_score) {
      best <- split_candidate
      candidates[[best_index]] <- best
    }

    # Repair and small-object regularization occur after correct component
    # selection, never on the complete raw binary image.
    timing$repair_start <- now_seconds()
    best <- repair_selected_mask(best, gray, cfg)
    best <- maybe_smooth_small_contour(best, cfg)
    timing$repair_seconds <- now_seconds() - timing$repair_start
    candidates[[best_index]] <- best

    # Re-score after repair; compute confidence from both absolute score and
    # margin to the second-best hypothesis.
    candidate_scores <- vapply(candidates, function(z) z$candidate_score, numeric(1))
    best_index <- which.max(candidate_scores)
    best <- candidates[[best_index]]
    if (is.null(best$contour_smoothed)) best <- maybe_smooth_small_contour(best, cfg)
    second_score <- if (length(candidate_scores) > 1L) sort(candidate_scores, decreasing = TRUE)[2] else 0
    confidence <- clamp(0.80 * best$candidate_score + 0.20 * max(best$candidate_score - second_score, 0))
    consensus <- candidate_consensus(candidates, best_index, cfg)
    local_candidate_selected <- grepl("local_fallback", best$stage, fixed = TRUE)
    local_forced_review <- used_local_fallback && isTRUE(cfg$local_fallback_requires_review)
    candidate_disagreement <- !isTRUE(consensus$stable)

    normalized <- normalize_contour(
      best$contour_smoothed,
      n = cfg$n_resampled,
      alignment_mode = cfg$normalization_alignment_mode,
      orientation = cfg$normalize_orientation,
      otolith_side = cfg$otolith_side,
      reflection = cfg$normalization_reflection,
      sign_convention = cfg$orientation_sign_convention,
      sign_tie_tolerance = cfg$orientation_sign_tie_tolerance
    )
    flags <- c(
      if (confidence < cfg$review_confidence) "low_confidence" else NULL,
      if (!best$diag$valid) "invalid_contour" else NULL,
      if (best$diag$radial_spike > cfg$max_radial_spike) "radial_spike" else NULL,
      if (best$diag$radial_spike_fraction > cfg$max_radial_spike_fraction) "frequent_radial_noise" else NULL,
      if (best$diag$self_intersection) "self_intersection" else NULL,
      if (normalized$pca_axis_ratio < cfg$near_circular_axis_ratio) "orientation_ambiguous" else NULL,
      if (best$repair_applied) "mask_repaired" else NULL,
      if (best$smoothing_applied) "contour_smoothed" else NULL,
      if (candidate_disagreement) "candidate_disagreement" else NULL,
      if (local_forced_review) "local_fallback_used" else NULL,
      if (isTRUE(object_support$available) &&
          best$metrics$support_distance_fraction > cfg$object_support_review_distance_fraction) {
        "object_support_centroid_mismatch"
      } else NULL,
      if (isTRUE(object_support$available) &&
          best$metrics$support_iou < (cfg$min_support_iou * 1.5)) {
        "weak_object_support_overlap"
      } else NULL,
      if (!isTRUE(object_support$available) && isTRUE(cfg$use_object_support_gate)) {
        "object_support_unavailable"
      } else NULL
    )
    status <- if (length(flags)) "review" else "accepted"

    # Extraction-process outputs for later calibration/optimization.
    timing$output_start <- now_seconds()
    raw_contour <- data.frame(x = best$contour[, 1], y = best$contour[, 2])
    exported_contour <- data.frame(x = best$contour_smoothed[, 1], y = best$contour_smoothed[, 2])
    normalized_contour <- data.frame(x = normalized$contour[, 1], y = normalized$contour[, 2])
    if (isTRUE(cfg$save_raw_contours)) {
      write.csv(raw_contour, file.path(dirs$csv_raw_contours, paste0(id, ".csv")), row.names = FALSE)
      write.csv(exported_contour, file.path(dirs$csv_selected_contours, paste0(id, ".csv")), row.names = FALSE)
      write.csv(normalized_contour, file.path(dirs$csv_normalized_contours, paste0(id, ".csv")), row.names = FALSE)
    }

    if (isTRUE(cfg$save_candidate_tables)) {
      candidate_table <- rbind_fill(lapply(seq_along(candidates), function(i) {
        candidate_summary_row(
          candidates[[i]], i, selected = i == best_index,
          iou_to_selected = if (i == best_index) 1 else mask_iou(candidates[[i]]$mask, best$mask),
          close_competitor = i %in% consensus$close_indices
        )
      }))
      candidate_table$file <- basename(img_path)
      candidate_table$population <- population
      write.csv(candidate_table, file.path(dirs$csv_candidate_summaries, paste0(id, ".csv")), row.names = FALSE)
    }

    if (should_write(cfg$save_masks, status)) {
      EBImage::writeImage(best$mask, file.path(dirs$png_selected_masks, paste0(id, ".png")))
    }
    if (should_write(cfg$save_previews, status)) {
      write_qc_preview(file.path(dirs$png_qc_previews, paste0(id, ".png")), gray, best, normalized, status, id)
    }
    normalized_preview_written <- FALSE
    if (should_write(cfg$save_normalized_previews, status)) {
      write_normalized_contour_preview(
        file.path(dirs$png_normalized_previews, paste0(id, ".png")),
        gray, best, normalized, status, id
      )
      normalized_preview_written <- TRUE
    }
    efd_written <- export_efd(normalized$contour, file.path(dirs$csv_efd, paste0(id, ".csv")), cfg)
    timing$output_seconds <- now_seconds() - timing$output_start

    mm <- morphometrics(best$mask, best$contour_smoothed)
    total_seconds <- now_seconds() - timing$total_start
    qc <- cbind(
      data.frame(
        file = basename(img_path),
        population = population,
        status = status,
        review_flags = if (length(flags)) paste(flags, collapse = ";") else "",
        confidence = confidence,
        selected_stage = best$stage,
        selected_method = best$method,
        selected_threshold = best$threshold,
        selected_local_offset = best$local_offset,
        n_candidates = length(candidates),
        used_local_fallback = used_local_fallback,
        local_candidate_selected = local_candidate_selected,
        local_fallback_forced_review = local_forced_review,
        selected_candidate_score = consensus$best_score,
        runner_up_candidate_score = consensus$runner_up_score,
        candidate_score_gap = consensus$score_gap,
        close_competitor_count = consensus$close_count,
        min_close_competitor_iou = consensus$min_close_iou,
        candidate_consensus_stable = consensus$stable,
        selected_component_label = best$metrics$label,
        selected_component_area_fraction = best$metrics$area_fraction,
        selected_component_contrast = best$metrics$contrast,
        selected_component_circularity = best$metrics$circularity,
        selected_component_radial_cv = best$metrics$radial_cv,
        selected_core_coverage = best$metrics$core_coverage,
        selected_edge_score = best$edge_score,
        object_support_available = object_support$available,
        object_support_reason = object_support$reason,
        object_support_threshold = object_support$threshold,
        object_support_area_px = object_support$area_px,
        object_support_area_fraction = object_support$area_fraction,
        object_support_centroid_x = object_support$centroid_x,
        object_support_centroid_y = object_support$centroid_y,
        selected_candidate_support_overlap_fraction = best$metrics$candidate_support_overlap_fraction,
        selected_support_containment = best$metrics$support_containment,
        selected_support_iou = best$metrics$support_iou,
        selected_support_distance_fraction = best$metrics$support_distance_fraction,
        selected_support_score = best$metrics$support_score,
        selected_support_gate_passed = best$metrics$support_gate_passed,
        contour_jump_ratio = best$diag$jump_ratio,
        contour_perimeter_hull_ratio = best$diag$perimeter_hull_ratio,
        contour_area_fraction_of_mask = best$diag$area_fraction_of_mask,
        contour_self_intersection = best$diag$self_intersection,
        contour_radial_spike = best$diag$radial_spike,
        contour_radial_spike_fraction = best$diag$radial_spike_fraction,
        contour_reason = best$diag$reason,
        mask_repair_applied = best$repair_applied,
        mask_repair_area_change = best$repair_area_change,
        contour_smoothing_applied = best$smoothing_applied,
        contour_smoothing_area_change = best$smoothing_area_change,
        contour_smoothing_max_displacement = best$smoothing_max_displacement,
        contour_smoothing_landmark_retention = best$smoothing_landmark_retention,
        contour_smoothing_iterations = best$smoothing_iterations,
        contour_smoothing_reason = best$smoothing_reason,
        normalization_orientation = normalized$orientation,
        normalization_alignment_mode = normalized$alignment_mode,
        normalization_display_y_inverted = normalized$display_y_inverted,
        otolith_side = normalized$otolith_side,
        normalization_reflection_mode = normalized$reflection_mode,
        normalization_reflection_applied = normalized$reflection_applied,
        normalization_transform_determinant = normalized$transform_determinant,
        normalization_pc1_sign_canonicalized = normalized$pc1_sign_canonicalized,
        normalization_rotation_deg = normalized$rotation_deg,
        normalization_pca_alignment_rotation_deg = normalized$pca_alignment_rotation_deg,
        normalization_orientation_rotation_deg = normalized$orientation_rotation_deg,
        normalization_flip_applied = normalized$orientation_flip_applied,
        normalization_sign_rule = normalized$orientation_sign_rule,
        normalization_contour_winding_reversed = normalized$contour_winding_reversed,
        normalization_scale = normalized$scale,
        normalization_pca_axis_ratio = normalized$pca_axis_ratio,
        normalized_preview_written = normalized_preview_written,
        efd_written = efd_written,
        image_width_px = nc,
        image_height_px = nr,
        read_seconds = timing$read_seconds,
        global_seconds = timing$global_seconds,
        local_seconds = timing$local_seconds,
        repair_seconds = timing$repair_seconds,
        output_seconds = timing$output_seconds,
        total_seconds = total_seconds,
        stringsAsFactors = FALSE
      ),
      mm
    )
    write.csv(qc, file.path(dirs$csv_diagnostics, paste0(id, ".csv")), row.names = FALSE)
    qc
  }, error = function(e) {
    fail <- empty_qc_row(basename(img_path), population, conditionMessage(e))
    fail$total_seconds <- now_seconds() - timing$total_start
    write.csv(fail, file.path(dirs$csv_diagnostics, paste0(id, ".csv")), row.names = FALSE)
    fail
  })
}
