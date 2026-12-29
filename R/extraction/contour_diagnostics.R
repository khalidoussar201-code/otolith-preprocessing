# Project authors: Omar Ben Cherif and Khalid Oussar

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
