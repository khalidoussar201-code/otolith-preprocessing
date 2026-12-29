# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# Candidate construction, selection, and conservative repair
# -----------------------------------------------------------------------------
construct_candidate <- function(mask, gray, roi_info, cfg, method, threshold = NA_real_,
                                stage = "global", local_offset = NA_real_, core_mask = NULL,
                                object_support = NULL) {
  labels <- EBImage::bwlabel(mask)
  table <- component_table(
    labels, gray, roi_info$edge, cfg,
    core_mask = core_mask, object_support = object_support
  )
  if (!nrow(table) || !is.finite(table$screen_score[1])) return(NULL)

  # Retain all screened components for diagnostics, but create a full mask only
  # for the winning component. This is a substantial speed-up for debris-rich images.
  best_metric <- table[1, , drop = FALSE]
  selected <- labels == best_metric$label
  selected <- fill_internal_holes(selected, cfg)
  outer <- extract_outer_contour(selected, cfg)
  if (is.null(outer)) return(NULL)

  edge_score <- edge_ring_score(selected, gray)
  diag_score <- 0.45 * exp(-max(0, outer$diag$jump_ratio - 2) / 3) +
    0.35 * exp(-max(0, outer$diag$perimeter_hull_ratio - 1) / 1.2) +
    0.20 * clamp(outer$diag$area_fraction_of_mask)
  candidate_score <- clamp(0.70 * best_metric$screen_score + 0.20 * diag_score +
                             0.10 * ifelse(is.na(edge_score), 0.5, edge_score))

  list(
    mask = selected,
    contour = outer$contour,
    diag = outer$diag,
    metrics = best_metric,
    component_table = table,
    method = method,
    threshold = threshold,
    stage = stage,
    local_offset = local_offset,
    edge_score = edge_score,
    candidate_score = candidate_score,
    repair_applied = FALSE,
    repair_area_change = 0,
    smoothing_applied = FALSE,
    smoothing_area_change = 0,
    smoothing_max_displacement = 0,
    smoothing_landmark_retention = 1,
    smoothing_iterations = 0L,
    smoothing_reason = "not_run",
    n_objects = nrow(table),
    object_support = object_support
  )
}

choose_repair_radius <- function(area_px, cfg) {
  if (is.na(area_px) || area_px < cfg$repair_min_area_px) return(0L)
  as.integer(cfg$repair_radius_large)
}

repair_selected_mask <- function(candidate, gray, cfg) {
  if (!isTRUE(cfg$enable_mask_repair)) return(candidate)
  needs_repair <- !candidate$diag$valid ||
    candidate$diag$radial_spike > cfg$max_radial_spike ||
    candidate$diag$perimeter_hull_ratio > cfg$max_perimeter_hull_ratio
  radius <- choose_repair_radius(candidate$metrics$area_px, cfg)
  if (!needs_repair || radius <= 0L) return(candidate)

  brush <- EBImage::makeBrush(2L * radius + 1L, shape = "disc")
  repaired_mask <- EBImage::closing(EBImage::opening(candidate$mask, brush), brush)
  repaired_mask <- fill_internal_holes(repaired_mask, cfg)
  area_change <- abs(sum(repaired_mask) - sum(candidate$mask)) / max(sum(candidate$mask), 1)
  if (area_change > cfg$max_repair_area_change) return(candidate)

  repaired_outer <- extract_outer_contour(repaired_mask, cfg)
  if (is.null(repaired_outer) || !repaired_outer$diag$valid) return(candidate)

  improved <- (repaired_outer$diag$perimeter_hull_ratio + repaired_outer$diag$radial_spike) <
    (candidate$diag$perimeter_hull_ratio + candidate$diag$radial_spike)
  if (!improved) return(candidate)

  candidate$mask <- repaired_mask
  candidate$contour <- repaired_outer$contour
  candidate$diag <- repaired_outer$diag
  candidate$edge_score <- edge_ring_score(repaired_mask, gray)
  candidate$candidate_score <- clamp(candidate$candidate_score + 0.03)
  candidate$repair_applied <- TRUE
  candidate$repair_area_change <- area_change
  candidate
}
