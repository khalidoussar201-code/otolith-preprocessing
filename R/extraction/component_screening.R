# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# Fast vectorized connected-component screening
# -----------------------------------------------------------------------------
component_table <- function(labels, gray, roi_edge, cfg, core_mask = NULL,
                            object_support = NULL) {
  label_vec <- as.integer(labels)
  max_label <- max(label_vec, na.rm = TRUE)
  if (!is.finite(max_label) || max_label < 1L) return(data.frame())

  foreground_idx <- which(label_vec > 0L)
  if (!length(foreground_idx)) return(data.frame())

  nr <- nrow(labels)
  nc <- ncol(labels)
  labs <- label_vec[foreground_idx]
  area <- tabulate(labs, nbins = max_label)
  row_index <- ((foreground_idx - 1L) %% nr) + 1L
  col_index <- ((foreground_idx - 1L) %/% nr) + 1L
  intensity <- as.numeric(gray)[foreground_idx]

  sum_x <- weighted_sum_by_label(col_index, labs, max_label)
  sum_y <- weighted_sum_by_label(row_index, labs, max_label)
  sum_intensity <- weighted_sum_by_label(intensity, labs, max_label)
  centroid_x <- safe_divide(sum_x, area)
  centroid_y <- safe_divide(sum_y, area)
  mean_intensity <- safe_divide(sum_intensity, area)

  # Touching the ROI boundary means the component may be a background field or
  # may be clipped. It is an exclusion, not merely a small score penalty.
  edge_ids <- unique(as.integer(labels[roi_edge]))
  edge_ids <- edge_ids[edge_ids > 0L]
  touches_roi_edge <- seq_len(max_label) %in% edge_ids

  # EBImage computes these object features in compiled/vectorized code.
  shape <- tryCatch(as.data.frame(EBImage::computeFeatures.shape(labels)), error = function(e) NULL)
  if (is.null(shape) || !nrow(shape)) return(data.frame())
  feature_labels <- suppressWarnings(as.integer(rownames(shape)))
  shape_index <- match(seq_len(max_label), feature_labels)
  perimeter <- shape$s.perimeter[shape_index]
  radius_mean <- shape$s.radius.mean[shape_index]
  radius_sd <- shape$s.radius.sd[shape_index]
  radial_cv <- safe_divide(radius_sd, radius_mean, default = Inf)
  circularity <- safe_divide(4 * pi * area, perimeter^2, default = 0)

  background <- as.numeric(gray)[label_vec == 0L]
  background_mean <- if (length(background)) mean(background, na.rm = TRUE) else 0
  contrast <- pmax(mean_intensity - background_mean, 0)

  core_coverage <- rep(NA_real_, max_label)
  if (!is.null(core_mask) && any(core_mask)) {
    core_labs <- label_vec[which(as.logical(core_mask))]
    core_labs <- core_labs[core_labs > 0L]
    overlap <- tabulate(core_labs, nbins = max_label)
    core_coverage <- overlap / max(sum(core_mask), 1)
  }

  # A gentle centre prior resolves ties but does not assume perfect centring.
  dx <- (centroid_x - (nc + 1) / 2) / max(nc, 1)
  dy <- (centroid_y - (nr + 1) / 2) / max(nr, 1)
  centrality <- exp(-5 * (dx^2 + dy^2))
  area_fraction <- area / (nr * nc)

  # Compare each threshold candidate to the independent otolith-scale support
  # mask. The two containment directions are complementary: a small inner bright
  # island has high candidate-overlap but low support-containment; a detached
  # rectangle has both near zero; a merged halo has lower IoU and often a large
  # centroid displacement. All calculations are vectorized by component label.
  support_available <- !is.null(object_support) && isTRUE(object_support$available) &&
    !is.null(object_support$mask) && is.finite(object_support$area_px) && object_support$area_px > 0
  support_overlap_fraction <- rep(NA_real_, max_label)
  support_containment <- rep(NA_real_, max_label)
  support_iou <- rep(NA_real_, max_label)
  support_distance_fraction <- rep(NA_real_, max_label)
  if (support_available) {
    support_labels <- label_vec[which(object_support$mask)]
    support_labels <- support_labels[support_labels > 0L]
    overlap_px <- tabulate(support_labels, nbins = max_label)
    support_overlap_fraction <- overlap_px / pmax(area, 1)
    support_containment <- overlap_px / max(object_support$area_px, 1)
    union_px <- area + object_support$area_px - overlap_px
    support_iou <- overlap_px / pmax(union_px, 1)
    support_distance_fraction <- sqrt(
      ((centroid_x - object_support$centroid_x) / max(nc, 1))^2 +
      ((centroid_y - object_support$centroid_y) / max(nr, 1))^2
    )
  }
  support_score <- if (support_available) {
    0.35 * clamp(support_overlap_fraction / 0.80) +
      0.35 * clamp(support_containment / 0.80) +
      0.30 * clamp(support_iou / 0.60)
  } else {
    rep(0, max_label)
  }
  support_gate_passed <- if (!isTRUE(cfg$use_object_support_gate)) {
    rep(TRUE, max_label)
  } else {
    support_available &
      support_overlap_fraction >= cfg$min_candidate_support_overlap &
      support_containment >= cfg$min_support_containment &
      support_iou >= cfg$min_support_iou
  }

  tab <- data.frame(
    label = seq_len(max_label),
    area_px = area,
    area_fraction = area_fraction,
    perimeter_px = perimeter,
    circularity = circularity,
    radial_cv = radial_cv,
    centroid_x = centroid_x,
    centroid_y = centroid_y,
    mean_intensity = mean_intensity,
    background_mean = background_mean,
    contrast = contrast,
    centrality = centrality,
    touches_roi_edge = touches_roi_edge,
    core_coverage = core_coverage,
    object_support_available = support_available,
    candidate_support_overlap_fraction = support_overlap_fraction,
    support_containment = support_containment,
    support_iou = support_iou,
    support_distance_fraction = support_distance_fraction,
    support_score = support_score,
    support_gate_passed = support_gate_passed,
    stringsAsFactors = FALSE
  )

  valid_area <- tab$area_fraction >= cfg$min_area_fraction &
    tab$area_fraction <= cfg$max_area_fraction
  valid_edge <- !cfg$reject_roi_edge_touch | !tab$touches_roi_edge
  area_score <- clamp(log1p(tab$area_fraction * 1000) / log1p(150))
  compact_score <- clamp(tab$circularity / 0.70)
  radial_score <- clamp(1 - tab$radial_cv / 1.2)
  contrast_score <- clamp(tab$contrast / 0.25)
  core_score <- ifelse(is.na(tab$core_coverage), 0.50, clamp(tab$core_coverage))

  # The support score is deliberately strong enough to dominate compact detached
  # artifacts, while the original geometry terms continue to discriminate among
  # candidates that represent the same physical otolith.
  tab$screen_score <- 0.22 * area_score + 0.13 * compact_score +
    0.10 * radial_score + 0.10 * contrast_score + 0.05 * tab$centrality +
    0.05 * core_score + 0.35 * tab$support_score
  tab$screen_score[!(valid_area & valid_edge & tab$support_gate_passed)] <- -Inf
  tab <- tab[order(tab$screen_score, tab$area_px, decreasing = TRUE), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}
