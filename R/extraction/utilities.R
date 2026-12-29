# Project authors: Omar Ben Cherif and Khalid Oussar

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
