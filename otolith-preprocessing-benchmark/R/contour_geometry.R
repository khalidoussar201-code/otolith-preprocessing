read_xy <- function(path) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("x", "y") %in% names(d))) stop("Contour CSV must contain numeric x and y columns: ", path)
  xy <- as.matrix(d[, c("x", "y"), drop = FALSE])
  storage.mode(xy) <- "double"
  if (ncol(xy) != 2L || nrow(xy) < 3L || any(!is.finite(xy))) stop("Invalid/non-finite contour coordinates: ", path)
  xy
}

clean_open_contour <- function(xy, tol = 1e-12) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  xy <- xy[apply(xy, 1L, function(z) all(is.finite(z))), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour has fewer than three finite vertices")
  if (sqrt(sum((xy[1L, ] - xy[nrow(xy), ])^2)) <= tol) xy <- xy[-nrow(xy), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour is degenerate after removing repeated closure point")
  keep <- c(TRUE, sqrt(rowSums((xy[-1L, , drop = FALSE] - xy[-nrow(xy), , drop = FALSE])^2)) > tol)
  xy <- xy[keep, , drop = FALSE]
  if (nrow(xy) > 2L && sqrt(sum((xy[1L, ] - xy[nrow(xy), ])^2)) <= tol) xy <- xy[-nrow(xy), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour is degenerate after duplicate-point removal")
  xy
}

resample_closed <- function(xy, n = 256L) {
  xy <- clean_open_contour(xy)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  seg <- sqrt(rowSums(diff(closed)^2))
  keep <- c(TRUE, seg > 1e-12)
  closed <- closed[keep, , drop = FALSE]
  seg <- sqrt(rowSums(diff(closed)^2))
  if (length(seg) < 3L || any(!is.finite(seg)) || sum(seg) <= 0) stop("Contour perimeter is zero or invalid")
  cum <- c(0, cumsum(seg))
  target <- seq(0, tail(cum, 1L), length.out = as.integer(n) + 1L)[-(as.integer(n) + 1L)]
  out <- cbind(
    stats::approx(cum, closed[, 1L], xout = target, ties = "ordered", rule = 2)$y,
    stats::approx(cum, closed[, 2L], xout = target, ties = "ordered", rule = 2)$y
  )
  colnames(out) <- c("x", "y")
  out
}

signed_area <- function(xy) {
  x <- xy[, 1L]; y <- xy[, 2L]
  sum(x * c(y[-1L], y[1L]) - c(x[-1L], x[1L]) * y) / 2
}

periodic_moving_average <- function(xy, radius = 1L, passes = 1L) {
  out <- as.matrix(xy)
  n <- nrow(out)
  radius <- as.integer(radius); passes <- as.integer(passes)
  if (radius < 1L || passes < 1L || n <= 2L * radius + 1L) stop("Invalid periodic smoothing parameters")
  for (pass in seq_len(passes)) {
    old <- out
    out[,] <- 0
    offsets <- seq.int(-radius, radius)
    for (offset in offsets) {
      idx <- ((seq_len(n) - 1L + offset) %% n) + 1L
      out <- out + old[idx, , drop = FALSE]
    }
    out <- out / length(offsets)
  }
  colnames(out) <- c("x", "y")
  out
}

rms_radius <- function(xy) {
  centered <- sweep(as.matrix(xy), 2L, colMeans(xy), "-")
  sqrt(mean(rowSums(centered^2)))
}

# Same phase/orientation convention in every condition. Principal-axis rotation,
# deterministic eigenvector sign, positive winding and a major-axis extremum start
# remove translation, arbitrary rotation, traversal direction and cyclic start,
# but do not alter global scale.
canonicalize_contour <- function(xy, tol = 1e-10) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  starts <- closed[-nrow(closed), , drop = FALSE]
  ends <- closed[-1L, , drop = FALSE]
  delta <- ends - starts
  seg_length <- sqrt(rowSums(delta^2))
  keep <- is.finite(seg_length) & seg_length > 1e-12
  starts <- starts[keep, , drop = FALSE]
  delta <- delta[keep, , drop = FALSE]
  seg_length <- seg_length[keep]
  total_length <- sum(seg_length)
  if (!is.finite(total_length) || total_length <= 0) stop("Cannot align a zero-perimeter contour")
  centre <- colSums((starts + delta / 2) * seg_length) / total_length
  z <- sweep(xy, 2L, centre, "-")
  zs <- sweep(starts, 2L, centre, "-")
  second_moment <- matrix(0, 2L, 2L)
  for (i in seq_len(nrow(zs))) {
    u <- zs[i, ]; v <- delta[i, ]
    second_moment <- second_moment + seg_length[i] * (tcrossprod(u) +
      (tcrossprod(u, v) + tcrossprod(v, u)) / 2 + tcrossprod(v) / 3)
  }
  eig <- eigen(second_moment / total_length, symmetric = TRUE)
  v <- eig$vectors[, 1L]
  proj <- as.numeric(z %*% v)
  vertex_weights <- (c(tail(seg_length, 1L), seg_length) + c(seg_length, head(seg_length, 1L))) / 2
  vertex_weights <- vertex_weights[seq_len(nrow(xy))]
  skew <- weighted.mean(proj^3, vertex_weights)
  sign_ambiguous <- abs(skew) <= tol * max(1, weighted.mean(abs(proj)^3, vertex_weights))
  if (!sign_ambiguous) {
    if (skew < 0) v <- -v
  } else {
    j <- which.max(abs(v))
    if (v[j] < 0) v <- -v
  }
  theta <- atan2(v[2L], v[1L])
  rot <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), nrow = 2L, byrow = TRUE)
  aligned <- z %*% rot
  colnames(aligned) <- c("x", "y")
  if (signed_area(aligned) < 0) aligned <- aligned[nrow(aligned):1L, , drop = FALSE]
  xmax <- max(aligned[, 1L])
  tied <- which(aligned[, 1L] >= xmax - tol * max(1, abs(xmax)))
  start <- tied[which.min(aligned[tied, 2L])]
  if (start > 1L) aligned <- aligned[c(seq.int(start, nrow(aligned)), seq_len(start - 1L)), , drop = FALSE]
  rownames(aligned) <- NULL
  list(xy = aligned, centroid_x = centre[1L], centroid_y = centre[2L],
       rms_before_scale_removal = rms_radius(aligned),
       axis_ratio = sqrt(max(eig$values[1L], 0) / max(eig$values[2L], .Machine$double.eps)),
       sign_ambiguous = sign_ambiguous)
}

prepare_condition <- function(raw_xy, smooth, remove_scale, cfg) {
  # Anchor phase and winding on the original polygon before resampling. If a
  # cyclic vertex shift is resampled first, the discrete sample grid shifts too.
  can <- canonicalize_contour(clean_open_contour(raw_xy))
  xy <- resample_closed(can$xy, cfg$point_count)
  xy <- sweep(xy, 2L, colMeans(xy), "-")
  if (isTRUE(smooth)) xy <- periodic_moving_average(xy, cfg$smoothing_radius, cfg$smoothing_passes)
  scale_value <- rms_radius(xy)
  if (!is.finite(scale_value) || scale_value <= .Machine$double.eps) stop("Non-positive or non-finite RMS radius")
  if (isTRUE(remove_scale)) xy <- xy / scale_value
  achieved_rms <- rms_radius(xy)
  list(xy = xy, original_rms = scale_value, achieved_rms = achieved_rms,
       axis_ratio = can$axis_ratio, sign_ambiguous = can$sign_ambiguous)
}

polygon_geometry <- function(xy) {
  x <- xy[, 1L]; y <- xy[, 2L]
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  perimeter <- sum(sqrt(rowSums(diff(closed)^2)))
  area <- abs(signed_area(xy))
  centroid <- colMeans(xy)
  centered <- sweep(xy, 2L, centroid, "-")
  bbox_w <- diff(range(x)); bbox_h <- diff(range(y))
  data.frame(n_points = nrow(xy), centroid_x = centroid[1L], centroid_y = centroid[2L],
             area = area, perimeter = perimeter, bbox_width = bbox_w, bbox_height = bbox_h,
             aspect_ratio = bbox_w / max(bbox_h, .Machine$double.eps),
             rms_radius = sqrt(mean(rowSums(centered^2))), stringsAsFactors = FALSE)
}

self_intersects <- function(xy, tol = 1e-12) {
  # O(n^2) exact segment check, vectorized over candidate segments for each edge.
  n <- nrow(xy)
  if (n < 4L) return(FALSE)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  for (i in seq_len(n)) {
    if (i + 2L > n) next
    j <- seq.int(i + 2L, n)
    j <- j[!(i == 1L & j == n)]
    if (!length(j)) next
    a <- closed[i, ]; b <- closed[i + 1L, ]
    c1 <- closed[j, , drop = FALSE]; d1 <- closed[j + 1L, , drop = FALSE]
    bbox <- pmax(pmin(a[1L], b[1L]), pmin(c1[, 1L], d1[, 1L])) <= pmin(pmax(a[1L], b[1L]), pmax(c1[, 1L], d1[, 1L])) + tol &
      pmax(pmin(a[2L], b[2L]), pmin(c1[, 2L], d1[, 2L])) <= pmin(pmax(a[2L], b[2L]), pmax(c1[, 2L], d1[, 2L])) + tol
    if (!any(bbox)) next
    c1 <- c1[bbox, , drop = FALSE]; d1 <- d1[bbox, , drop = FALSE]
    cross <- function(u, v, w) (v[1L] - u[1L]) * (w[, 2L] - u[2L]) - (v[2L] - u[2L]) * (w[, 1L] - u[1L])
    o1 <- cross(a, b, c1); o2 <- cross(a, b, d1)
    # Each candidate row represents its own segment.
    direction <- d1 - c1
    side <- function(point) direction[, 1L] * (point[2L] - c1[, 2L]) -
                            direction[, 2L] * (point[1L] - c1[, 1L])
    o3 <- side(a)
    o4 <- side(b)
    if (any(o1 * o2 < -tol & o3 * o4 < -tol)) return(TRUE)
  }
  FALSE
}

contour_displacement <- function(base, other) {
  d <- sqrt(rowSums((base - other)^2))
  c(mean_displacement = mean(d), q95_displacement = unname(stats::quantile(d, .95)),
    max_displacement = max(d))
}
