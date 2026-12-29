# Project authors: Omar Ben Cherif and Khalid Oussar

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
