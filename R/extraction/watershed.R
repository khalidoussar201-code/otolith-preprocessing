# Project authors: Omar Ben Cherif and Khalid Oussar

maybe_watershed_split <- function(candidate, core_mask, gray, roi_info, cfg) {
  if (!isTRUE(cfg$use_watershed_fallback) || is.null(core_mask) || !any(core_mask)) return(NULL)
  suspected_merge <- candidate$diag$perimeter_hull_ratio > cfg$max_perimeter_hull_ratio ||
    candidate$metrics$radial_cv > 0.60
  if (!suspected_merge) return(NULL)

  split_labels <- tryCatch(
    EBImage::watershed(EBImage::distmap(candidate$mask), tolerance = cfg$watershed_tolerance, ext = cfg$watershed_ext),
    error = function(e) NULL
  )
  if (is.null(split_labels) || max(split_labels) < 2) return(NULL)
  label_vector <- as.integer(split_labels)
  core_labels <- label_vector[which(core_mask)]
  core_labels <- core_labels[core_labels > 0]
  if (!length(core_labels)) return(NULL)
  winner <- which.max(tabulate(core_labels, nbins = max(label_vector)))
  split_mask <- split_labels == winner
  split_mask <- fill_internal_holes(split_mask, cfg)
  out <- extract_outer_contour(split_mask, cfg)
  if (is.null(out) || !out$diag$valid) return(NULL)

  # Retain the split only when it improves the contour geometry. Its score is
  # adjusted from the original hypothesis by the observed improvement, rather
  # than being penalized automatically merely because a fallback was used.
  old_badness <- candidate$diag$perimeter_hull_ratio + candidate$diag$radial_spike
  new_badness <- out$diag$perimeter_hull_ratio + out$diag$radial_spike
  if (!is.finite(old_badness) || !is.finite(new_badness) || new_badness >= old_badness) return(NULL)
  geometry_gain <- old_badness - new_badness
  candidate$mask <- split_mask
  candidate$contour <- out$contour
  candidate$diag <- out$diag
  candidate$edge_score <- edge_ring_score(split_mask, gray)
  candidate$method <- paste0(candidate$method, "+watershed")
  candidate$stage <- paste0(candidate$stage, "+watershed")
  candidate$candidate_score <- clamp(candidate$candidate_score + 0.05 * geometry_gain)
  candidate
}

candidate_summary_row <- function(candidate, candidate_id, selected = FALSE,
                                  iou_to_selected = NA_real_, close_competitor = FALSE) {
  data.frame(
    candidate_id = candidate_id,
    selected = selected,
    stage = candidate$stage,
    method = candidate$method,
    threshold = candidate$threshold,
    local_offset = candidate$local_offset,
    candidate_score = candidate$candidate_score,
    edge_score = candidate$edge_score,
    n_screened_objects = candidate$n_objects,
    label = candidate$metrics$label,
    component_area_px = candidate$metrics$area_px,
    component_area_fraction = candidate$metrics$area_fraction,
    circularity = candidate$metrics$circularity,
    radial_cv = candidate$metrics$radial_cv,
    component_contrast = candidate$metrics$contrast,
    centroid_x = candidate$metrics$centroid_x,
    centroid_y = candidate$metrics$centroid_y,
    touches_roi_edge = candidate$metrics$touches_roi_edge,
    core_coverage = candidate$metrics$core_coverage,
    object_support_available = candidate$metrics$object_support_available,
    candidate_support_overlap_fraction = candidate$metrics$candidate_support_overlap_fraction,
    support_containment = candidate$metrics$support_containment,
    support_iou = candidate$metrics$support_iou,
    support_distance_fraction = candidate$metrics$support_distance_fraction,
    support_score = candidate$metrics$support_score,
    support_gate_passed = candidate$metrics$support_gate_passed,
    contour_jump_ratio = candidate$diag$jump_ratio,
    contour_perimeter_hull_ratio = candidate$diag$perimeter_hull_ratio,
    contour_area_fraction_of_mask = candidate$diag$area_fraction_of_mask,
    contour_self_intersection = candidate$diag$self_intersection,
    contour_radial_spike = candidate$diag$radial_spike,
    contour_radial_spike_fraction = candidate$diag$radial_spike_fraction,
    contour_reason = candidate$diag$reason,
    repair_applied = candidate$repair_applied,
    repair_area_change = candidate$repair_area_change,
    contour_smoothing_applied = candidate$smoothing_applied,
    contour_smoothing_area_change = candidate$smoothing_area_change,
    contour_smoothing_max_displacement = candidate$smoothing_max_displacement,
    contour_smoothing_landmark_retention = candidate$smoothing_landmark_retention,
    contour_smoothing_iterations = candidate$smoothing_iterations,
    contour_smoothing_reason = candidate$smoothing_reason,
    iou_to_selected = iou_to_selected,
    close_competitor = close_competitor,
    stringsAsFactors = FALSE
  )
}
