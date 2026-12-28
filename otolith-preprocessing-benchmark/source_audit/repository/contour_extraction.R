# ============================================================================
# contour_extraction_parallel_v4_2_vertical.R
# Robust, performance-oriented, and cross-platform parallel otolith contour
# extraction for morphometrics
#
# Designed for the SEANOE otolith-image workflow and the defect cases reviewed
# in contoure_defact.zip. The pipeline uses a fast global stage first and only
# invokes local adaptive thresholding or watershed on uncertain images.
#
# Main protections:
#   * Bright-foreground only, ROI-edge rejection, and strict maximum area stop
#     selection of the dark background rectangle.
#   * Vectorized component features replace expensive full-image scans per
#     particle. Full masks and contours are created only for short-listed
#     candidates.
#   * A high-threshold core anchors lower-threshold candidates, so the outer
#     rim can be recovered without attaching unrelated bright debris.
#   * An independent blurred bright-object support mask hard-rejects detached
#     background components and inner bright islands before contour extraction.
#   * Selected masks are repaired only when a conservative repair improves QC
#     and changes area by less than a configured tolerance. Enclosed holes may
#     be filled, but convex-hull filling is avoided so real notches/lobes remain.
#   * The exported contour uses adaptive feature-preserving regularization:
#     high-frequency stair steps and isolated spikes are reduced on the
#     perimeter-resampled curve, while persistent coarse-scale curvature is
#     protected and displacement/area/landmark guards can reject the smoothing.
#   * Contour topology, self-intersection, jump, radial-spike, hull-ratio,
#     neighbor-competition, and orientation-ambiguity diagnostics drive an
#     accepted/review/rejected decision.
#   * Each run exports image-, candidate-, parameter-, and timing-level data
#     for subsequent threshold/parameter optimization and manual labelling.
#
# Required package: EBImage (Bioconductor)
# Optional package: Momocs (elliptic Fourier descriptor export)
# ============================================================================

suppressPackageStartupMessages({
  if (!requireNamespace("EBImage", quietly = TRUE)) {
    stop("EBImage is required. Install it with: BiocManager::install('EBImage')")
  }
  if (!requireNamespace("future", quietly = TRUE) || !requireNamespace("future.apply", quietly = TRUE)) {
    stop(
      "Parallel execution requires future and future.apply. Install once with: ",
      "install.packages(c('future', 'future.apply'))"
    )
  }
})

# -----------------------------------------------------------------------------
# Project locations
# -----------------------------------------------------------------------------
if (!exists("project_path")) {
  if (interactive() && requireNamespace("tcltk", quietly = TRUE)) {
    project_path <- tcltk::tk_choose.dir(caption = "Select PROJECT ROOT folder")
  } else {
    project_path <- getwd()
  }
}
if (is.null(project_path) || length(project_path) != 1L || is.na(project_path) || project_path == "") {
  stop("No project folder selected.")
}

resources_folder <- file.path(project_path, "Resources")
# Per-image outputs are stored as Results/Contours/<population>/<format>/<result_type>/.
# Every per-image file retains the original source-image filename stem; folders
# distinguish raw, selected, normalized, diagnostic, and visualization products.
output_folder <- file.path(project_path, "Results", "Contours")

# -----------------------------------------------------------------------------
# User configuration
# -----------------------------------------------------------------------------
CONFIG <- list(
  pipeline_version = "v4.2.2_parallel_feature_preserving_contour",
  extensions = "\\.(jpg|jpeg|png|tif|tiff)$",

  # Biological/acquisition assumption for the reviewed SEANOE images.
  polarity = "bright",
  roi_margin = 0.01,
  min_area_fraction = 0.001,
  max_area_fraction = 0.45,
  reject_roi_edge_touch = TRUE,

  # Fast global stage. q70 supplies a conservative high-intensity core. The
  # other masks test whether a larger, connected outer rim remains plausible.
  fast_threshold_methods = c("otsu", "q50", "q60", "q70"),
  core_threshold_method = "q70",

  # Local adaptive stage is conditional: it runs only when the global stage is
  # absent or uncertain. EBImage::thresh is used instead of repeated gblur
  # candidates because it is the package's dedicated fast local threshold.
  use_local_fallback = TRUE,
  local_window = 35L,
  local_offsets = c(-0.01, 0.00, 0.01),
  fallback_confidence = 0.78,

  # A local fallback is a processing path, not automatically a contour defect.
  # Retain TRUE only when deliberately collecting an over-inclusive manual-QC set.
  local_fallback_requires_review = FALSE,
  candidate_consensus_score_window = 0.03,
  candidate_consensus_min_iou = 0.88,

  # Left-otolith orientation convention. The original script preserved image
  # coordinates and plotted (x, -y). Retain that convention by default: the
  # normalized CSV is centred/scaled but is NOT rotated or mirrored; its preview
  # uses x, -y only as a Cartesian display convention. PCA alignment remains an
  # explicit optional mode for analyses that need rotational standardization.
  otolith_side = "left",                         # left | right | unspecified
  normalization_alignment_mode = "original_image", # original_image | pca_vertical | pca_horizontal
  normalize_orientation = "vertical",             # retained for PCA-aligned modes only
  normalization_reflection = "none",              # none | mirror_x | mirror_y
  orientation_sign_convention = "source_image_pc1", # retained for PCA-aligned modes only
  orientation_sign_tie_tolerance = 1e-8,

  # Conservative post-selection repair. The operation is not applied unless it
  # improves topology/roughness and preserves area within the stated tolerance.
  enable_mask_repair = TRUE,
  repair_min_area_px = 1800L,
  repair_radius_large = 1L,
  max_repair_area_change = 0.035,

  # Optional targeted fallback for a candidate that is strongly suspected of
  # being merged with adjacent material. Keep FALSE until checked against an
  # independently labelled validation subset.
  use_watershed_fallback = FALSE,
  watershed_tolerance = 1,
  watershed_ext = 1,

  # Dominant-object evidence gate. A blurred grayscale support mask estimates the
  # physical bright otolith body independently of each candidate threshold. This
  # prevents detached rectangular background components and small inner regions
  # from winning merely because they are compact or high-contrast.
  use_object_support_gate = TRUE,
  object_support_blur_sigma = 6,
  object_support_threshold_method = "otsu",
  object_support_min_area_fraction = 0.01,
  object_support_max_area_fraction = 0.70,
  min_candidate_support_overlap = 0.35,
  min_support_containment = 0.35,
  min_support_iou = 0.20,
  object_support_review_distance_fraction = 0.18,

  # Contour and QC settings.
  n_resampled = 256L,
  topology_points = 128L,
  min_contour_points = 40L,
  max_jump_ratio = 6.0,
  max_perimeter_hull_ratio = 2.00,
  max_radial_spike = 0.16,
  max_radial_spike_fraction = 0.08,
  min_contour_area_fraction = 0.0005,
  near_circular_axis_ratio = 1.08,
  review_confidence = 0.75,
  small_object_area_px = 4500L,
  small_object_smoothing_iterations = 1L,
  max_smoothing_area_change = 0.030,

  # Feature-preserving contour regularization. The smoother acts on a
  # perimeter-resampled contour, not on the binary image. Smoothing is reduced
  # where curvature remains prominent at a coarser scale, which preserves
  # persistent biological notches/lobes while removing one-pixel stair steps and
  # isolated angular spikes. A contour is accepted only when topology and area
  # remain within the existing conservative limits.
  enable_feature_preserving_smoothing = TRUE,
  feature_smoothing_apply_to_all = TRUE,
  feature_smoothing_iterations = 2L,
  feature_smoothing_base_alpha = 0.42,
  feature_smoothing_scale = 7L,
  feature_preserve_quantile = 0.78,
  feature_preserve_strength = 0.90,
  feature_max_displacement_fraction = 0.018,
  feature_min_landmark_retention = 0.70,
  feature_smoothing_requires_improvement = TRUE,
  preserve_nonconvex_details = TRUE,
  fill_internal_holes_only = TRUE,

  # Output controls. review_only greatly reduces PNG/mask I/O for clean images
  # without changing segmentation or contour coordinates.
  save_previews = "review_only",       # all | review_only | none
  save_normalized_previews = "all",    # all | review_only | none; dedicated vertical contour figures
  save_masks = "review_only",          # all | review_only | none
  save_candidate_tables = TRUE,
  save_raw_contours = TRUE,
  compute_efd = TRUE,
  efd_harmonics = 20L,

  # Parallelism is applied across images with separate R sessions, so it works
  # in RStudio and on Windows, Linux, and macOS. Eight workers are supported;
  # choose a lower value if RAM becomes limiting during a representative batch.
  # Shared project default; may be overridden by OTOLITH_WORKERS.
  workers = suppressWarnings(as.integer(Sys.getenv("OTOLITH_WORKERS", "8"))),
  future_scheduling = 2L
)

# -----------------------------------------------------------------------------
# Small utilities
# -----------------------------------------------------------------------------
clamp <- function(x, lo = 0, hi = 1) pmin(hi, pmax(lo, x))
now_seconds <- function() as.numeric(proc.time()[3])

safe_divide <- function(a, b, default = NA_real_) {
  out <- rep(default, length(a))
  ok <- is.finite(a) & is.finite(b) & abs(b) > .Machine$double.eps
  out[ok] <- a[ok] / b[ok]
  out
}

weighted_sum_by_label <- function(values, labels, n_labels) {
  aggregated <- rowsum(values, group = labels, reorder = FALSE)
  out <- numeric(n_labels)
  out[as.integer(rownames(aggregated))] <- as.numeric(aggregated[, 1])
  out
}

rbind_fill <- function(items) {
  items <- Filter(function(z) !is.null(z) && nrow(z) > 0, items)
  if (!length(items)) return(data.frame())
  columns <- unique(unlist(lapply(items, names), use.names = FALSE))
  aligned <- lapply(items, function(z) {
    missing <- setdiff(columns, names(z))
    for (nm in missing) z[[nm]] <- NA
    z[, columns, drop = FALSE]
  })
  do.call(rbind, aligned)
}

make_output_dirs <- function(pop_output_folder) {
  # Return a named LIST—not a named character vector—because the caller uses
  # dirs$csv_raw_contours, dirs$png_normalized_previews, etc. A character
  # vector does not support the $ operator and caused the previous failure.
  #
  # Each result type has its own folder so every per-image output can retain
  # the original image stem exactly, e.g. image_001.jpg -> image_001.csv/png.
  dirs <- list(
    csv_raw_contours = file.path(pop_output_folder, "csv", "raw_contours"),
    csv_selected_contours = file.path(pop_output_folder, "csv", "selected_contours"),
    csv_normalized_contours = file.path(pop_output_folder, "csv", "normalized_contours"),
    csv_candidate_summaries = file.path(pop_output_folder, "csv", "candidate_summaries"),
    csv_diagnostics = file.path(pop_output_folder, "csv", "diagnostics"),
    csv_efd = file.path(pop_output_folder, "csv", "elliptic_fourier_descriptors"),
    png_selected_masks = file.path(pop_output_folder, "png", "selected_masks"),
    png_qc_previews = file.path(pop_output_folder, "png", "qc_previews"),
    png_normalized_previews = file.path(pop_output_folder, "png", "normalized_contour_previews")
  )
  created <- vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE)
  ready <- vapply(dirs, dir.exists, logical(1))
  if (!all(created | ready)) {
    missing <- paste(names(dirs)[!(created | ready)], collapse = ", ")
    stop("Could not create output directory/directories: ", missing)
  }
  dirs
}

should_write <- function(mode, status) {
  identical(mode, "all") || (identical(mode, "review_only") && status != "accepted")
}

# Fast exact prefilter for the segment-intersection predicate. A pair whose
# axis-aligned bounding boxes do not overlap cannot intersect. The subsequent
# predicate is unchanged, so this cannot turn an invalid contour into a valid
# one; it only avoids needless arithmetic for clearly separated segment pairs.
segment_bbox_overlap <- function(a, b, c, d, tol = 1e-9) {
  x_overlap <- max(min(a[1], b[1]), min(c[1], d[1])) <=
    min(max(a[1], b[1]), max(c[1], d[1])) + tol
  y_overlap <- max(min(a[2], b[2]), min(c[2], d[2])) <=
    min(max(a[2], b[2]), max(c[2], d[2])) + tol
  x_overlap && y_overlap
}

# IoU is calculated only for similarly scored candidates after screening. It
# tests whether the score winner and its close competitors represent the same
# physical otolith rather than penalising use of a local threshold by itself.
mask_iou <- function(mask_a, mask_b) {
  intersection <- sum(mask_a & mask_b)
  union <- sum(mask_a | mask_b)
  as.numeric(safe_divide(intersection, union, default = 0))[1]
}

candidate_consensus <- function(candidates, best_index, cfg) {
  scores <- vapply(candidates, function(z) z$candidate_score, numeric(1))
  best_score <- scores[best_index]
  runner_up_score <- if (length(scores) > 1L) sort(scores, decreasing = TRUE)[2] else NA_real_
  score_gap <- if (is.finite(runner_up_score)) best_score - runner_up_score else NA_real_
  close_indices <- which(seq_along(candidates) != best_index &
    (best_score - scores) <= cfg$candidate_consensus_score_window)
  close_iou <- if (length(close_indices)) {
    vapply(close_indices, function(i) mask_iou(candidates[[best_index]]$mask, candidates[[i]]$mask), numeric(1))
  } else {
    numeric()
  }
  list(
    best_score = best_score,
    runner_up_score = runner_up_score,
    score_gap = score_gap,
    close_indices = close_indices,
    close_count = length(close_indices),
    min_close_iou = if (length(close_iou)) min(close_iou) else NA_real_,
    stable = !length(close_iou) || all(close_iou >= cfg$candidate_consensus_min_iou)
  )
}

# -----------------------------------------------------------------------------
# Image and threshold helpers
# -----------------------------------------------------------------------------
otsu_threshold <- function(x, nbreaks = 256L) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (!length(x) || diff(range(x)) < .Machine$double.eps) return(0.5)
  h <- hist(x, breaks = seq(0, 1, length.out = nbreaks + 1L), plot = FALSE)
  p <- h$counts / max(sum(h$counts), 1)
  centers <- h$mids
  omega <- cumsum(p)
  mu <- cumsum(p * centers)
  mu_total <- sum(p * centers)
  sigma_between <- (mu_total * omega - mu)^2 / (omega * (1 - omega) + 1e-12)
  centers[which.max(sigma_between)]
}

threshold_value <- function(gray, method) {
  values <- as.numeric(gray)
  values <- values[is.finite(values)]
  switch(method,
    otsu = otsu_threshold(values),
    q50 = as.numeric(stats::quantile(values, 0.50, names = FALSE)),
    q60 = as.numeric(stats::quantile(values, 0.60, names = FALSE)),
    q70 = as.numeric(stats::quantile(values, 0.70, names = FALSE)),
    q80 = as.numeric(stats::quantile(values, 0.80, names = FALSE)),
    stop("Unknown threshold method: ", method)
  )
}

make_roi <- function(nr, nc, margin) {
  r1 <- max(1L, floor(nr * margin) + 1L)
  r2 <- min(nr, ceiling(nr * (1 - margin)))
  c1 <- max(1L, floor(nc * margin) + 1L)
  c2 <- min(nc, ceiling(nc * (1 - margin)))
  mask <- matrix(FALSE, nrow = nr, ncol = nc)
  mask[r1:r2, c1:c2] <- TRUE
  edge <- matrix(FALSE, nrow = nr, ncol = nc)
  edge[r1, c1:c2] <- TRUE
  edge[r2, c1:c2] <- TRUE
  edge[r1:r2, c1] <- TRUE
  edge[r1:r2, c2] <- TRUE
  list(mask = mask, edge = edge, bounds = c(r1 = r1, r2 = r2, c1 = c1, c2 = c2))
}

make_global_mask <- function(gray, threshold, roi) {
  (gray >= threshold) & roi
}

make_local_mask <- function(gray, window, offset, roi) {
  EBImage::thresh(gray, w = window, h = window, offset = offset) & roi
}

# Estimate the dominant bright object independently from threshold candidates.
# This is an evidence anchor, not the final contour: it is intentionally blurred
# to suppress small bright debris and preserve the full otolith-scale support.
make_object_support <- function(gray, roi_info, cfg) {
  if (!isTRUE(cfg$use_object_support_gate)) {
    return(list(available = FALSE, reason = "disabled", mask = NULL,
                area_px = NA_real_, area_fraction = NA_real_,
                centroid_x = NA_real_, centroid_y = NA_real_, threshold = NA_real_))
  }
  support_gray <- tryCatch(
    EBImage::gblur(gray, sigma = cfg$object_support_blur_sigma),
    error = function(e) gray
  )
  threshold <- tryCatch(
    threshold_value(support_gray, cfg$object_support_threshold_method),
    error = function(e) NA_real_
  )
  if (!is.finite(threshold)) {
    return(list(available = FALSE, reason = "threshold_failed", mask = NULL,
                area_px = NA_real_, area_fraction = NA_real_,
                centroid_x = NA_real_, centroid_y = NA_real_, threshold = threshold))
  }
  support_binary <- (support_gray >= threshold) & roi_info$mask
  support_labels <- tryCatch(EBImage::bwlabel(support_binary), error = function(e) NULL)
  if (is.null(support_labels)) {
    return(list(available = FALSE, reason = "label_failed", mask = NULL,
                area_px = NA_real_, area_fraction = NA_real_,
                centroid_x = NA_real_, centroid_y = NA_real_, threshold = threshold))
  }
  labels_vec <- as.integer(support_labels)
  max_label <- max(labels_vec, na.rm = TRUE)
  if (!is.finite(max_label) || max_label < 1L) {
    return(list(available = FALSE, reason = "no_support_component", mask = NULL,
                area_px = NA_real_, area_fraction = NA_real_,
                centroid_x = NA_real_, centroid_y = NA_real_, threshold = threshold))
  }
  areas <- tabulate(labels_vec, nbins = max_label)
  fractions <- areas / (nrow(gray) * ncol(gray))
  valid <- which(fractions >= cfg$object_support_min_area_fraction &
                   fractions <= cfg$object_support_max_area_fraction)
  if (!length(valid)) {
    return(list(available = FALSE, reason = "support_area_out_of_range", mask = NULL,
                area_px = NA_real_, area_fraction = NA_real_,
                centroid_x = NA_real_, centroid_y = NA_real_, threshold = threshold))
  }
  winner <- valid[which.max(areas[valid])]
  support_mask <- support_labels == winner
  support_mask <- EBImage::fillHull(support_mask)
  support_area <- sum(support_mask)
  support_points <- which(support_mask, arr.ind = TRUE)
  list(
    available = is.finite(support_area) && support_area > 0,
    reason = "ok",
    mask = support_mask,
    area_px = support_area,
    area_fraction = support_area / (nrow(gray) * ncol(gray)),
    centroid_x = if (nrow(support_points)) mean(support_points[, 2]) else NA_real_,
    centroid_y = if (nrow(support_points)) mean(support_points[, 1]) else NA_real_,
    threshold = threshold
  )
}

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

# -----------------------------------------------------------------------------
# Contour geometry and quality diagnostics
# -----------------------------------------------------------------------------
signed_area <- function(xy) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  x <- xy[, 1]
  y <- xy[, 2]
  sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y) / 2
}

resample_closed <- function(xy, n = 256L) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  xy <- xy[apply(xy, 1, function(z) all(is.finite(z))), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour has fewer than three valid points.")
  xy <- xy[c(TRUE, rowSums(abs(diff(xy))) > 0), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour is degenerate after duplicate removal.")
  closed <- rbind(xy, xy[1, , drop = FALSE])
  seg <- sqrt(rowSums(diff(closed)^2))
  keep <- c(TRUE, seg > 0)
  closed <- closed[keep, , drop = FALSE]
  seg <- sqrt(rowSums(diff(closed)^2))
  cumlen <- c(0, cumsum(seg))
  total <- tail(cumlen, 1)
  if (!is.finite(total) || total <= 0) stop("Contour perimeter is zero.")
  target <- seq(0, total, length.out = n + 1L)[-(n + 1L)]
  out <- cbind(
    approx(cumlen, closed[, 1], xout = target, ties = "ordered", rule = 2)$y,
    approx(cumlen, closed[, 2], xout = target, ties = "ordered", rule = 2)$y
  )
  colnames(out) <- c("x", "y")
  out
}

segment_intersection <- function(a, b, c, d, tol = 1e-9) {
  cross <- function(u, v, w) {
    (v[1] - u[1]) * (w[2] - u[2]) - (v[2] - u[2]) * (w[1] - u[1])
  }
  o1 <- cross(a, b, c)
  o2 <- cross(a, b, d)
  o3 <- cross(c, d, a)
  o4 <- cross(c, d, b)
  (o1 * o2 < -tol) && (o3 * o4 < -tol)
}

has_self_intersection <- function(xy) {
  n <- nrow(xy)
  if (n < 5L) return(FALSE)
  closed <- rbind(xy, xy[1, , drop = FALSE])
  for (i in seq_len(n)) {
    j_start <- i + 2L
    if (j_start > n) next
    for (j in j_start:n) {
      # Adjacent first/last ring segments share the closing vertex by design.
      if (i == 1L && j == n) next
      a <- closed[i, ]
      b <- closed[i + 1L, ]
      c <- closed[j, ]
      d <- closed[j + 1L, ]
      if (segment_bbox_overlap(a, b, c, d) && segment_intersection(a, b, c, d)) {
        return(TRUE)
      }
    }
  }
  FALSE
}

rolling_radial_metrics <- function(xy) {
  centre <- colMeans(xy)
  radius <- sqrt(rowSums(sweep(xy, 2, centre, "-")^2))
  n <- length(radius)
  if (n < 9L || !all(is.finite(radius))) {
    return(list(max_deviation = Inf, fraction = 1, radius_cv = Inf))
  }
  pad <- c(tail(radius, 3), radius, head(radius, 3))
  baseline <- stats::runmed(pad, k = 7, endrule = "median")[4:(n + 3)]
  denominator <- max(stats::median(radius), 1e-8)
  deviation <- abs(radius - baseline) / denominator
  list(
    max_deviation = max(deviation, na.rm = TRUE),
    fraction = mean(deviation > 0.08, na.rm = TRUE),
    radius_cv = stats::sd(radius) / denominator
  )
}

contour_diagnostics <- function(xy, mask_area, cfg) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  if (nrow(xy) < cfg$min_contour_points) {
    return(list(valid = FALSE, reason = "too_few_points", jump_ratio = Inf,
                perimeter = NA_real_, area = NA_real_, perimeter_hull_ratio = Inf,
                area_fraction_of_mask = 0, self_intersection = NA,
                radial_spike = Inf, radial_spike_fraction = 1))
  }

  closed <- rbind(xy, xy[1, , drop = FALSE])
  distance <- sqrt(rowSums(diff(closed)^2))
  positive <- distance[distance > 0]
  if (!length(positive)) {
    return(list(valid = FALSE, reason = "zero_perimeter", jump_ratio = Inf,
                perimeter = 0, area = 0, perimeter_hull_ratio = Inf,
                area_fraction_of_mask = 0, self_intersection = NA,
                radial_spike = Inf, radial_spike_fraction = 1))
  }

  perimeter <- sum(distance)
  jump_ratio <- max(distance) / max(stats::median(positive), 1e-8)
  area <- abs(signed_area(xy))
  hull_index <- chull(xy[, 1], xy[, 2])
  hull <- rbind(xy[hull_index, , drop = FALSE], xy[hull_index[1], , drop = FALSE])
  hull_perimeter <- sum(sqrt(rowSums(diff(hull)^2)))
  perimeter_hull_ratio <- perimeter / max(hull_perimeter, 1e-8)
  area_fraction_of_mask <- area / max(mask_area, 1)

  topology <- tryCatch(resample_closed(xy, cfg$topology_points), error = function(e) NULL)
  self_intersection <- if (is.null(topology)) TRUE else has_self_intersection(topology)
  radial <- if (is.null(topology)) {
    list(max_deviation = Inf, fraction = 1)
  } else {
    rolling_radial_metrics(topology)
  }

  valid <- is.finite(area) && area > 0 &&
    jump_ratio <= cfg$max_jump_ratio &&
    perimeter_hull_ratio <= cfg$max_perimeter_hull_ratio &&
    area_fraction_of_mask >= cfg$min_contour_area_fraction &&
    !isTRUE(self_intersection)

  reasons <- c(
    if (!is.finite(area) || area <= 0) "zero_area" else NULL,
    if (jump_ratio > cfg$max_jump_ratio) "large_jump" else NULL,
    if (perimeter_hull_ratio > cfg$max_perimeter_hull_ratio) "branched_or_spiky" else NULL,
    if (area_fraction_of_mask < cfg$min_contour_area_fraction) "small_contour" else NULL,
    if (isTRUE(self_intersection)) "self_intersection" else NULL,
    if (radial$max_deviation > cfg$max_radial_spike) "radial_spike" else NULL
  )

  list(
    valid = valid,
    reason = if (length(reasons)) paste(reasons, collapse = ";") else "ok",
    jump_ratio = jump_ratio,
    perimeter = perimeter,
    area = area,
    perimeter_hull_ratio = perimeter_hull_ratio,
    area_fraction_of_mask = area_fraction_of_mask,
    self_intersection = self_intersection,
    radial_spike = radial$max_deviation,
    radial_spike_fraction = radial$fraction
  )
}

extract_outer_contour <- function(mask, cfg) {
  lab <- EBImage::bwlabel(mask)
  contours <- tryCatch(EBImage::ocontour(lab), error = function(e) NULL)
  if (is.null(contours) || !length(contours)) return(NULL)
  mask_area <- sum(mask)
  diagnostics <- lapply(contours, contour_diagnostics, mask_area = mask_area, cfg = cfg)
  valid_index <- which(vapply(diagnostics, function(z) isTRUE(z$valid), logical(1)))
  if (!length(valid_index)) return(NULL)
  # Do not assume contours[[1]] is the exterior biological boundary. Choose the
  # largest valid enclosed area, which is robust when occlusion produces holes.
  enclosed <- vapply(valid_index, function(i) diagnostics[[i]]$area, numeric(1))
  index <- valid_index[which.max(enclosed)]
  list(contour = as.matrix(contours[[index]][, 1:2, drop = FALSE]), diag = diagnostics[[index]])
}

edge_ring_score <- function(mask, gray) {
  brush <- EBImage::makeBrush(5, shape = "disc")
  outer <- EBImage::dilate(mask, brush) & !mask
  inner <- mask & !EBImage::erode(mask, brush)
  if (!any(outer) || !any(inner)) return(NA_real_)
  value <- mean(as.numeric(gray)[which(inner)]) - mean(as.numeric(gray)[which(outer)])
  clamp(value / 0.15)
}

# Fill only enclosed holes, not the full convex hull. Convex-hull filling can
# bridge real otolith notches and lobes, which are morphometrically meaningful.
# A hole is background connected to neither image border; all exterior-connected
# background remains background. This is topology repair without inventing a
# boundary across a genuine concavity.
fill_internal_holes <- function(mask, cfg) {
  mask <- as.matrix(mask) != 0
  if (!isTRUE(cfg$preserve_nonconvex_details) || !isTRUE(cfg$fill_internal_holes_only)) {
    return(EBImage::fillHull(mask))
  }
  nr <- nrow(mask)
  nc <- ncol(mask)
  background <- EBImage::bwlabel(!mask)
  n_labels <- max(as.integer(background), na.rm = TRUE)
  if (!is.finite(n_labels) || n_labels < 1L) return(mask)
  border_labels <- unique(c(
    as.integer(background[1, ]),
    as.integer(background[nr, ]),
    as.integer(background[, 1]),
    as.integer(background[, nc])
  ))
  border_labels <- border_labels[border_labels > 0L]
  holes <- background > 0 & !(background %in% border_labels)
  mask | holes
}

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

smooth_contour_once <- function(xy) {
  n <- nrow(xy)
  previous <- xy[c(n, seq_len(n - 1L)), , drop = FALSE]
  following <- xy[c(seq.int(2L, n), 1L), , drop = FALSE]
  (previous + 2 * xy + following) / 4
}

circular_mean_contour <- function(xy, radius = 1L) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  n <- nrow(xy)
  radius <- max(1L, as.integer(radius))
  offsets <- seq.int(-radius, radius)
  out <- matrix(0, nrow = n, ncol = 2L)
  for (offset in offsets) {
    idx <- ((seq_len(n) - 1L + offset) %% n) + 1L
    out <- out + xy[idx, , drop = FALSE]
  }
  out / length(offsets)
}

contour_turning_curvature <- function(xy) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  n <- nrow(xy)
  if (n < 5L) return(rep(0, n))
  previous <- xy[c(n, seq_len(n - 1L)), , drop = FALSE]
  following <- xy[c(2:n, 1L), , drop = FALSE]
  v1 <- xy - previous
  v2 <- following - xy
  cross <- v1[, 1] * v2[, 2] - v1[, 2] * v2[, 1]
  dot <- rowSums(v1 * v2)
  angle <- abs(atan2(cross, dot))
  angle[!is.finite(angle)] <- 0
  angle
}

contour_landmark_retention <- function(raw, smoothed, cfg) {
  scale <- max(1L, as.integer(cfg$feature_smoothing_scale))
  raw_coarse <- circular_mean_contour(raw, radius = max(1L, floor(scale / 2)))
  smoothed_coarse <- circular_mean_contour(smoothed, radius = max(1L, floor(scale / 2)))
  raw_curvature <- contour_turning_curvature(raw_coarse)
  smoothed_curvature <- contour_turning_curvature(smoothed_coarse)
  if (!length(raw_curvature) || !any(is.finite(raw_curvature))) return(1)
  threshold <- as.numeric(stats::quantile(raw_curvature, cfg$feature_preserve_quantile, na.rm = TRUE, names = FALSE))
  landmarks <- which(raw_curvature >= threshold &
    raw_curvature >= c(tail(raw_curvature, 1), raw_curvature[-length(raw_curvature)]) &
    raw_curvature >= c(raw_curvature[-1], raw_curvature[1]))
  if (!length(landmarks)) return(1)
  retention <- smoothed_curvature[landmarks] / pmax(raw_curvature[landmarks], 1e-8)
  mean(pmin(pmax(retention, 0), 1), na.rm = TRUE)
}

feature_preserving_smooth_contour <- function(raw, cfg) {
  raw <- resample_closed(raw, cfg$n_resampled)
  if (!isTRUE(cfg$enable_feature_preserving_smoothing)) {
    return(list(contour = raw, applied = FALSE, area_change = 0,
                max_displacement = 0, landmark_retention = 1,
                iterations = 0L, reason = "disabled"))
  }

  is_small <- FALSE
  preserve_scale <- max(1L, as.integer(cfg$feature_smoothing_scale))
  coarse <- circular_mean_contour(raw, radius = max(1L, floor(preserve_scale / 2)))
  coarse_curvature <- contour_turning_curvature(coarse)
  threshold <- as.numeric(stats::quantile(
    coarse_curvature, cfg$feature_preserve_quantile, na.rm = TRUE, names = FALSE
  ))
  excess <- pmax(coarse_curvature - threshold, 0)
  protected <- excess / max(max(excess, na.rm = TRUE), 1e-8)
  protected <- pmin(pmax(protected, 0), 1)

  smoothed <- raw
  n_iterations <- if (isTRUE(cfg$feature_smoothing_apply_to_all) || is_small) {
    max(1L, as.integer(cfg$feature_smoothing_iterations))
  } else {
    0L
  }
  for (i in seq_len(n_iterations)) {
    target <- circular_mean_contour(smoothed, radius = 1L)
    alpha <- cfg$feature_smoothing_base_alpha *
      (1 - cfg$feature_preserve_strength * protected)
    alpha <- pmin(pmax(alpha, 0.04), cfg$feature_smoothing_base_alpha)
    smoothed <- smoothed + alpha * (target - smoothed)
  }

  displacement <- sqrt(rowSums((smoothed - raw)^2))
  contour_scale <- sqrt(max(abs(signed_area(raw)) / pi, 1))
  max_displacement <- max(displacement, na.rm = TRUE) / contour_scale
  if (is.finite(cfg$feature_max_displacement_fraction) &&
      max_displacement > cfg$feature_max_displacement_fraction) {
    shrink <- cfg$feature_max_displacement_fraction / max(max_displacement, 1e-8)
    smoothed <- raw + shrink * (smoothed - raw)
    displacement <- sqrt(rowSums((smoothed - raw)^2))
    max_displacement <- max(displacement, na.rm = TRUE) / contour_scale
  }

  raw_area <- abs(signed_area(raw))
  smoothed_area <- abs(signed_area(smoothed))
  area_change <- abs(smoothed_area - raw_area) / max(raw_area, 1)
  retention <- contour_landmark_retention(raw, smoothed, cfg)
  list(
    contour = smoothed,
    applied = any(displacement > 1e-8),
    area_change = area_change,
    max_displacement = max_displacement,
    landmark_retention = retention,
    iterations = n_iterations,
    reason = "adaptive_curvature_preserving"
  )
}

maybe_smooth_small_contour <- function(candidate, cfg) {
  raw <- resample_closed(candidate$contour, cfg$n_resampled)
  result <- feature_preserving_smooth_contour(raw, cfg)
  raw_diag <- contour_diagnostics(raw, sum(candidate$mask), cfg)
  smoothed_diag <- contour_diagnostics(result$contour, sum(candidate$mask), cfg)

  raw_badness <- max(0, raw_diag$radial_spike - cfg$max_radial_spike) +
    0.25 * max(0, raw_diag$jump_ratio - cfg$max_jump_ratio) +
    0.50 * max(0, raw_diag$perimeter_hull_ratio - cfg$max_perimeter_hull_ratio)
  smoothed_badness <- max(0, smoothed_diag$radial_spike - cfg$max_radial_spike) +
    0.25 * max(0, smoothed_diag$jump_ratio - cfg$max_jump_ratio) +
    0.50 * max(0, smoothed_diag$perimeter_hull_ratio - cfg$max_perimeter_hull_ratio)
  geometry_ok <- isTRUE(smoothed_diag$valid) &&
    result$area_change <= cfg$max_smoothing_area_change &&
    result$landmark_retention >= cfg$feature_min_landmark_retention
  improvement_ok <- smoothed_badness <= raw_badness + 1e-8
  accept <- geometry_ok && (!isTRUE(cfg$feature_smoothing_requires_improvement) || improvement_ok)

  candidate$contour_smoothed <- if (accept) result$contour else raw
  candidate$smoothing_applied <- accept && result$applied
  candidate$smoothing_area_change <- if (accept) result$area_change else 0
  candidate$smoothing_max_displacement <- if (accept) result$max_displacement else 0
  candidate$smoothing_landmark_retention <- if (accept) result$landmark_retention else 1
  candidate$smoothing_iterations <- if (accept) result$iterations else 0L
  candidate$smoothing_reason <- if (accept) result$reason else paste(
    c(if (!geometry_ok) "geometry_or_landmark_guard" else NULL,
      if (!improvement_ok) "no_geometry_improvement" else NULL), collapse = ";"
  )
  candidate
}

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

# -----------------------------------------------------------------------------
# Contour normalization and morphometric descriptors
# -----------------------------------------------------------------------------
rotation_matrix <- function(angle_radians) {
  matrix(
    c(cos(angle_radians), -sin(angle_radians),
      sin(angle_radians),  cos(angle_radians)),
    nrow = 2, byrow = TRUE
  )
}

normalize_contour <- function(contour, n = 256L, alignment_mode = "original_image",
                              orientation = "vertical", otolith_side = "left",
                              reflection = "none", sign_convention = "source_image_pc1",
                              sign_tie_tolerance = 1e-8) {
  alignment_mode <- match.arg(alignment_mode, c("original_image", "pca_vertical", "pca_horizontal"))
  orientation <- match.arg(orientation, c("vertical", "horizontal"))
  otolith_side <- match.arg(otolith_side, c("left", "right", "unspecified"))
  reflection <- match.arg(reflection, c("none", "mirror_x", "mirror_y"))
  sign_convention <- match.arg(sign_convention, c("source_image_pc1", "longer_positive_major_axis"))
  xy <- resample_closed(contour, n)
  centre <- colMeans(xy)
  centered <- sweep(xy, 2, centre, "-")
  pc <- prcomp(centered, center = FALSE, scale. = FALSE)
  vector <- pc$rotation[, 1]
  axis_ratio <- if (length(pc$sdev) >= 2L) pc$sdev[1] / max(pc$sdev[2], 1e-8) else Inf

  # `original_image` exactly reproduces the coordinate convention of the
  # user's original script: keep x and y directions from EBImage::ocontour,
  # then only centre and scale. This preserves the apparent left-otolith side.
  pc1_sign_canonicalized <- FALSE
  orientation_flip_applied <- FALSE
  if (identical(alignment_mode, "original_image")) {
    aligned <- centered
    pca_rotation <- 0
    orientation_rotation <- 0
    effective_orientation <- "original_image"
    sign_rule <- "none_image_orientation_preserved"
  } else {
    requested_orientation <- if (identical(alignment_mode, "pca_vertical")) "vertical" else "horizontal"
    source_axis_component <- if (abs(vector[2]) > sign_tie_tolerance) vector[2] else vector[1]
    if (identical(sign_convention, "source_image_pc1") && source_axis_component < 0) {
      vector <- -vector
      pc1_sign_canonicalized <- TRUE
    }
    major_axis_angle <- atan2(vector[2], vector[1])
    pca_rotation <- major_axis_angle
    orientation_rotation <- if (identical(requested_orientation, "vertical")) -pi / 2 else 0
    aligned <- centered %*% rotation_matrix(pca_rotation) %*% rotation_matrix(orientation_rotation)
    effective_orientation <- requested_orientation
    if (identical(sign_convention, "longer_positive_major_axis")) {
      major_column <- if (identical(requested_orientation, "vertical")) 2L else 1L
      positive_extent <- max(aligned[, major_column])
      negative_extent <- -min(aligned[, major_column])
      extent_tolerance <- sign_tie_tolerance * max(1, positive_extent, negative_extent)
      if (positive_extent < negative_extent - extent_tolerance) {
        aligned <- -aligned
        orientation_flip_applied <- TRUE
      }
      sign_rule <- "longer_positive_major_axis"
    } else {
      sign_rule <- "source_image_positive_pc1"
    }
  }

  scale_value <- sqrt(mean(rowSums(aligned^2)))
  aligned <- aligned / max(scale_value, 1e-8)

  # Reflection is opt-in and recorded. The left-otolith default is `none`.
  reflection_applied <- !identical(reflection, "none")
  if (identical(reflection, "mirror_x")) aligned[, 1] <- -aligned[, 1]
  if (identical(reflection, "mirror_y")) aligned[, 2] <- -aligned[, 2]
  transform_determinant <- if (reflection_applied) -1 else 1

  # Standardizing coordinate sequence changes neither point positions nor side.
  winding_reversed <- signed_area(aligned) < 0
  if (winding_reversed) aligned <- aligned[nrow(aligned):1, , drop = FALSE]
  colnames(aligned) <- c("x", "y")
  total_rotation <- pca_rotation + orientation_rotation + if (orientation_flip_applied) pi else 0
  total_rotation_deg <- atan2(sin(total_rotation), cos(total_rotation)) * 180 / pi
  list(
    contour = aligned,
    centroid_x = centre[1],
    centroid_y = centre[2],
    rotation_deg = total_rotation_deg,
    pca_alignment_rotation_deg = pca_rotation * 180 / pi,
    orientation_rotation_deg = orientation_rotation * 180 / pi,
    orientation = effective_orientation,
    alignment_mode = alignment_mode,
    display_y_inverted = TRUE,
    otolith_side = otolith_side,
    reflection_mode = reflection,
    reflection_applied = reflection_applied,
    transform_determinant = transform_determinant,
    pc1_sign_canonicalized = pc1_sign_canonicalized,
    orientation_flip_applied = orientation_flip_applied,
    orientation_sign_rule = sign_rule,
    contour_winding_reversed = winding_reversed,
    scale = scale_value,
    pca_axis_ratio = axis_ratio
  )
}

morphometrics <- function(mask, contour) {
  points <- which(mask, arr.ind = TRUE)
  x <- points[, 2]
  y <- points[, 1]
  closed <- rbind(contour, contour[1, , drop = FALSE])
  perimeter <- sum(sqrt(rowSums(diff(closed)^2)))
  hull_index <- chull(x, y)
  hull <- rbind(cbind(x[hull_index], y[hull_index]), cbind(x[hull_index[1]], y[hull_index[1]]))
  hull_area <- abs(sum(hull[-nrow(hull), 1] * hull[-1, 2] - hull[-1, 1] * hull[-nrow(hull), 2])) / 2
  data.frame(
    area_px = nrow(points),
    perimeter_px = perimeter,
    width_px = diff(range(x)) + 1,
    height_px = diff(range(y)) + 1,
    aspect_ratio = (diff(range(x)) + 1) / max(diff(range(y)) + 1, 1),
    circularity = 4 * pi * nrow(points) / max(perimeter^2, 1),
    solidity = nrow(points) / max(hull_area, 1),
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# QC visualisation and tabular exports
# -----------------------------------------------------------------------------
plot_mask_explicit <- function(mask, main = "Selected binary mask") {
  nr <- nrow(mask)
  nc <- ncol(mask)
  image(
    x = seq_len(nc), y = seq_len(nr), z = t(mask[nr:1, , drop = FALSE]),
    col = c("black", "white"), axes = FALSE, asp = 1, useRaster = TRUE,
    main = main, xlab = "", ylab = ""
  )
  box()
}

write_qc_preview <- function(path, gray, candidate, normalized, status, title_id) {
  png(path, width = 1800, height = 950, res = 150)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 3), mar = c(3, 3, 3, 1))
  plot(gray)
  title(main = paste(title_id, "|", status))
  lines(candidate$contour_smoothed[, 1], candidate$contour_smoothed[, 2], col = "red", lwd = 2)
  plot_mask_explicit(candidate$mask, paste("Mask |", candidate$method))
  plot(normalized$contour[, 1], normalized$contour[, 2], type = "l", asp = 1,
       col = "navy", lwd = 2,
       main = paste("Normalized contour (", normalized$orientation, ")", sep = ""),
       xlab = "normalized x", ylab = "normalized y")
}

# Dedicated two-panel visual QC preview. The left panel uses the original
# grayscale image with the selected extracted contour overlaid; the right panel
# visualizes the exact same normalized coordinates written to CSV. The long PCA
# axis is vertical when CONFIG$normalize_orientation is "vertical".
write_normalized_contour_preview <- function(path, gray, candidate, normalized, status, title_id) {
    xy <- normalized$contour
    # Reproduce the original script's plot(x, -y) display convention without
    # changing the normalized CSV coordinates or applying a data reflection.
    display_xy <- cbind(xy[, 1], -xy[, 2])
    axis_limit <- max(abs(display_xy)) * 1.15
  axis_limit <- max(axis_limit, 1.10)
  png(path, width = 2200, height = 1150, res = 150)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(5.8, 4.8, 4.6, 1.2), las = 1)

  # Left: image-space verification of the selected biological boundary.
  plot(gray)
  title(
    main = paste(title_id, "| Original image + selected contour"),
    sub = paste("Status:", status, "| Method:", candidate$method),
    col.main = "white", col.sub = "white"
  )
  lines(candidate$contour_smoothed[, 1], candidate$contour_smoothed[, 2], col = "#D7301F", lwd = 3)
  legend(
    "bottomleft", legend = "Selected extracted contour", col = "#D7301F",
    lty = 1, lwd = 3, bty = "n", cex = 0.85, text.col = "white"
  )

  # Right: shape-space verification of the normalized contour exported to CSV.
  plot(
    display_xy[, 1], display_xy[, 2], type = "n", asp = 1,
    xlim = c(-axis_limit, axis_limit), ylim = c(-axis_limit, axis_limit),
    xlab = "Normalized x", ylab = "-Normalized y (original display convention)",
    main = paste(title_id, "| Normalized contour"),
    sub = paste0(
      "Alignment: ", normalized$alignment_mode,
      " | Side: ", normalized$otolith_side,
      " | Reflection: ", normalized$reflection_mode,
      " | Unit RMS radius"
    )
  )
  abline(h = 0, v = 0, col = "grey75", lty = 3, lwd = 1)
  pca_aligned <- normalized$alignment_mode %in% c("pca_vertical", "pca_horizontal")
  if (identical(normalized$orientation, "vertical")) {
    abline(v = 0, col = "#6A5ACD", lty = 2, lwd = 2)
  } else if (identical(normalized$orientation, "horizontal")) {
    abline(h = 0, col = "#6A5ACD", lty = 2, lwd = 2)
  }
  lines(display_xy[, 1], display_xy[, 2], col = "#08306B", lwd = 3)
  points(0, 0, pch = 16, col = "#B2182B", cex = 1.15)
  if (pca_aligned) {
    major_coordinate <- if (identical(normalized$orientation, "vertical")) display_xy[, 2] else display_xy[, 1]
    positive_end <- which.max(major_coordinate)
    negative_end <- which.min(major_coordinate)
    points(display_xy[c(positive_end, negative_end), 1], display_xy[c(positive_end, negative_end), 2],
           pch = 21, bg = "white", col = "#08306B", cex = 1.1)
    legend(
      "topright",
      legend = c("Normalized outline", "Centroid", "Major-axis direction"),
      col = c("#08306B", "#B2182B", "#6A5ACD"),
      lty = c(1, NA, 2), pch = c(NA, 16, NA), lwd = c(3, NA, 2),
      bty = "n", cex = 0.85
    )
  } else {
    legend(
      "topright", legend = c("Normalized outline", "Centroid"),
      col = c("#08306B", "#B2182B"), lty = c(1, NA), pch = c(NA, 16),
      lwd = c(3, NA), bty = "n", cex = 0.85
    )
  }
  box(col = "grey45")
  invisible(TRUE)
}

export_efd <- function(normalized_contour, path, cfg) {
  if (!isTRUE(cfg$compute_efd) || !requireNamespace("Momocs", quietly = TRUE)) return(FALSE)
  ef <- tryCatch(
    Momocs::efourier(as.matrix(normalized_contour), nb.h = cfg$efd_harmonics, norm = FALSE, smooth.it = 0),
    error = function(e) NULL
  )
  if (is.null(ef)) return(FALSE)
  coefficients <- unlist(ef[c("an", "bn", "cn", "dn")])
  if (!length(coefficients)) return(FALSE)
  write.csv(as.data.frame(as.list(coefficients)), path, row.names = FALSE)
  TRUE
}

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

# -----------------------------------------------------------------------------
# Batch driver and calibration export
# -----------------------------------------------------------------------------
write_config_export <- function(path, cfg) {
  values <- vapply(cfg, function(z) paste(z, collapse = ";"), character(1))
  write.csv(data.frame(parameter = names(values), value = unname(values), stringsAsFactors = FALSE), path, row.names = FALSE)
}

if (!dir.exists(resources_folder)) stop("Resources folder not found: ", resources_folder)
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
batch_metadata_folder <- file.path(output_folder, "_batch_metadata")
dir.create(batch_metadata_folder, recursive = TRUE, showWarnings = FALSE)
write_config_export(file.path(batch_metadata_folder, "effective_configuration.csv"), CONFIG)

population_folders <- list.dirs(resources_folder, recursive = FALSE, full.names = TRUE)
if (!length(population_folders)) stop("No population subfolders found in Resources/.")

# Parallel input list: all supported image files in every immediate population
# subfolder of Resources/. Each image is independent and writes only files named
# from its own image ID, so no two workers write the same output file.
detected_cores <- parallel::detectCores(logical = TRUE)
if (is.na(detected_cores) || detected_cores < 1L) detected_cores <- 1L
reserve_cores <- suppressWarnings(as.integer(Sys.getenv("OTOLITH_RESERVE_LOGICAL_CORES", "0")))
if (is.na(reserve_cores) || reserve_cores < 0L) reserve_cores <- 0L
max_safe_workers <- max(1L, as.integer(detected_cores) - reserve_cores)
requested_workers <- as.integer(CONFIG$workers)
if (is.na(requested_workers) || requested_workers < 1L) requested_workers <- 1L
worker_count <- min(requested_workers, max_safe_workers)

# multisession is deliberately used instead of multicore/mclapply: it is safe in
# RStudio and works on Windows, Linux, and macOS. Each worker is an independent
# R process, so choose worker_count according to available RAM.
future::plan(future::multisession, workers = worker_count)

batch_start <- Sys.time()
all_qc <- list()
for (population_folder in population_folders) {
  population <- basename(population_folder)
  images <- list.files(population_folder, pattern = CONFIG$extensions, ignore.case = TRUE, full.names = TRUE)
  if (!length(images)) next
  pop_output_folder <- file.path(output_folder, population)
  dir.create(pop_output_folder, recursive = TRUE, showWarnings = FALSE)

  # Independent image jobs: the same process_one() algorithm is used as v3.
  # Scheduling creates multiple chunks per worker to balance slow local-fallback
  # images without making one R process per image unnecessarily.
  worker <- function(path) process_one(path, population, pop_output_folder, CONFIG)
  result <- future.apply::future_lapply(
    images,
    worker,
    future.packages = "EBImage",
    future.seed = TRUE,
    future.scheduling = CONFIG$future_scheduling
  )
  all_qc[[population]] <- rbind_fill(result)
}
future::plan(future::sequential)

batch_qc <- rbind_fill(all_qc)
if (nrow(batch_qc)) {
  write.csv(batch_qc, file.path(batch_metadata_folder, "batch_extraction_diagnostics.csv"), row.names = FALSE)

  # This is intentionally one row per image rather than per contour point. Add
  # manual labels after review, then use it to tune thresholds/weights without
  # relabelling the raw images.
  calibration <- batch_qc
  calibration$manual_status <- ""            # accepted | review | rejected
  calibration$manual_defect_class <- ""      # e.g. inward_boundary, debris, merge
  calibration$manual_boundary_score <- NA_real_ # 0-1 agreement with visible margin
  calibration$manual_notes <- ""
  write.csv(calibration, file.path(batch_metadata_folder, "calibration_template.csv"), row.names = FALSE)
}

run_manifest <- data.frame(
  pipeline_version = CONFIG$pipeline_version,
  started_at = format(batch_start, tz = "UTC", usetz = TRUE),
  finished_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  images_processed = if (nrow(batch_qc)) nrow(batch_qc) else 0L,
  accepted = if (nrow(batch_qc)) sum(batch_qc$status == "accepted", na.rm = TRUE) else 0L,
  review = if (nrow(batch_qc)) sum(batch_qc$status == "review", na.rm = TRUE) else 0L,
  rejected = if (nrow(batch_qc)) sum(batch_qc$status == "rejected", na.rm = TRUE) else 0L,
  mean_seconds_per_image = if (nrow(batch_qc) && "total_seconds" %in% names(batch_qc)) mean(batch_qc$total_seconds, na.rm = TRUE) else NA_real_,
  EBImage_version = as.character(utils::packageVersion("EBImage")),
  parallel_backend = "future::multisession",
  detected_logical_cores = detected_cores,
  workers_requested = requested_workers,
  workers_used = worker_count,
  future_scheduling = CONFIG$future_scheduling,
  Momocs_available = requireNamespace("Momocs", quietly = TRUE),
  stringsAsFactors = FALSE
)
write.csv(run_manifest, file.path(batch_metadata_folder, "run_manifest.csv"), row.names = FALSE)

message("Finished. Review _batch_metadata/batch_extraction_diagnostics.csv, _batch_metadata/calibration_template.csv, and per-image PNG previews before morphometric analysis.")

# References incorporated into the method report:
# SEANOE dataset: https://www.seanoe.org/data/00798/91023/
# EBImage: https://bioc.r-universe.dev/EBImage
# EBImage adaptive threshold: https://rdrr.io/bioc/EBImage/man/thresh.html
# EBImage connected components: https://rdrr.io/bioc/EBImage/man/bwlabel.html
# EBImage contours: https://rdrr.io/bioc/EBImage/man/ocontour.html
# Momocs Fourier descriptor documentation: https://momx.github.io/Momocs/reference/efourier.html
