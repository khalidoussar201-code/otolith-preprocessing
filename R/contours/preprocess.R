# Project authors: Omar Ben Cherif and Khalid Oussar

clean_open_contour <- function(xy, tol = 1e-12) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  xy <- xy[apply(xy, 1L, function(z) all(is.finite(z))), , drop = FALSE]
  if (nrow(xy) < 3L) {
    stop("Contour has fewer than three finite vertices")
  }
  if (sqrt(sum((xy[1L, ] - xy[nrow(xy), ])^2)) <= tol) {
    xy <- xy[-nrow(xy), , drop = FALSE]
  }
  if (nrow(xy) < 3L) {
    stop("Contour is degenerate after removing repeated closure point")
  }
  keep <- c(
    TRUE,
    sqrt(rowSums((xy[-1L, , drop = FALSE] - xy[-nrow(xy), , drop = FALSE])^2)) >
      tol
  )
  xy <- xy[keep, , drop = FALSE]
  if (nrow(xy) > 2L && sqrt(sum((xy[1L, ] - xy[nrow(xy), ])^2)) <= tol) {
    xy <- xy[-nrow(xy), , drop = FALSE]
  }
  if (nrow(xy) < 3L) {
    stop("Contour is degenerate after duplicate-point removal")
  }
  xy
}

resample_closed <- function(xy, n = 256L) {
  xy <- clean_open_contour(xy)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  seg <- sqrt(rowSums(diff(closed)^2))
  keep <- c(TRUE, seg > 1e-12)
  closed <- closed[keep, , drop = FALSE]
  seg <- sqrt(rowSums(diff(closed)^2))
  if (length(seg) < 3L || any(!is.finite(seg)) || sum(seg) <= 0) {
    stop("Contour perimeter is zero or invalid")
  }
  cum <- c(0, cumsum(seg))
  target <- seq(0, tail(cum, 1L), length.out = as.integer(n) + 1L)[
    -(as.integer(n) + 1L)
  ]
  out <- cbind(
    stats::approx(
      cum,
      closed[, 1L],
      xout = target,
      ties = "ordered",
      rule = 2
    )$y,
    stats::approx(
      cum,
      closed[, 2L],
      xout = target,
      ties = "ordered",
      rule = 2
    )$y
  )
  colnames(out) <- c("x", "y")
  out
}

signed_area <- function(xy) {
  x <- xy[, 1L]
  y <- xy[, 2L]
  sum(x * c(y[-1L], y[1L]) - c(x[-1L], x[1L]) * y) / 2
}

periodic_moving_average <- function(xy, radius = 1L, passes = 1L) {
  out <- as.matrix(xy)
  n <- nrow(out)
  radius <- as.integer(radius)
  passes <- as.integer(passes)
  if (radius < 1L || passes < 1L || n <= 2L * radius + 1L) {
    stop("Invalid periodic smoothing parameters")
  }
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
  if (!is.finite(total_length) || total_length <= 0) {
    stop("Cannot align a zero-perimeter contour")
  }
  centre <- colSums((starts + delta / 2) * seg_length) / total_length
  z <- sweep(xy, 2L, centre, "-")
  zs <- sweep(starts, 2L, centre, "-")
  second_moment <- matrix(0, 2L, 2L)
  for (i in seq_len(nrow(zs))) {
    u <- zs[i, ]
    v <- delta[i, ]
    second_moment <- second_moment +
      seg_length[i] *
        (tcrossprod(u) +
          (tcrossprod(u, v) + tcrossprod(v, u)) / 2 +
          tcrossprod(v) / 3)
  }
  eig <- eigen(second_moment / total_length, symmetric = TRUE)
  v <- eig$vectors[, 1L]
  proj <- as.numeric(z %*% v)
  vertex_weights <- (c(tail(seg_length, 1L), seg_length) +
    c(seg_length, head(seg_length, 1L))) /
    2
  vertex_weights <- vertex_weights[seq_len(nrow(xy))]
  skew <- weighted.mean(proj^3, vertex_weights)
  sign_ambiguous <- abs(skew) <=
    tol * max(1, weighted.mean(abs(proj)^3, vertex_weights))
  if (!sign_ambiguous) {
    if (skew < 0) v <- -v
  } else {
    j <- which.max(abs(v))
    if (v[j] < 0) v <- -v
  }
  theta <- atan2(v[2L], v[1L])
  rot <- matrix(
    c(cos(theta), -sin(theta), sin(theta), cos(theta)),
    nrow = 2L,
    byrow = TRUE
  )
  aligned <- z %*% rot
  colnames(aligned) <- c("x", "y")
  if (signed_area(aligned) < 0) {
    aligned <- aligned[nrow(aligned):1L, , drop = FALSE]
  }
  xmax <- max(aligned[, 1L])
  tied <- which(aligned[, 1L] >= xmax - tol * max(1, abs(xmax)))
  start <- tied[which.min(aligned[tied, 2L])]
  if (start > 1L) {
    aligned <- aligned[
      c(seq.int(start, nrow(aligned)), seq_len(start - 1L)),
      ,
      drop = FALSE
    ]
  }
  rownames(aligned) <- NULL
  list(
    xy = aligned,
    centroid_x = centre[1L],
    centroid_y = centre[2L],
    rms_before_scale_removal = rms_radius(aligned),
    axis_ratio = sqrt(
      max(eig$values[1L], 0) / max(eig$values[2L], .Machine$double.eps)
    ),
    sign_ambiguous = sign_ambiguous
  )
}

prepare_condition <- function(raw_xy, smooth, remove_scale, cfg) {
  # Anchor phase and winding on the original polygon before resampling. If a
  # cyclic vertex shift is resampled first, the discrete sample grid shifts too.
  can <- canonicalize_contour(clean_open_contour(raw_xy))
  xy <- resample_closed(can$xy, cfg$point_count)
  xy <- sweep(xy, 2L, colMeans(xy), "-")
  if (isTRUE(smooth)) {
    xy <- periodic_moving_average(
      xy,
      cfg$smoothing_radius,
      cfg$smoothing_passes
    )
  }
  scale_value <- rms_radius(xy)
  if (!is.finite(scale_value) || scale_value <= .Machine$double.eps) {
    stop("Non-positive or non-finite RMS radius")
  }
  if (isTRUE(remove_scale)) {
    xy <- xy / scale_value
  }
  achieved_rms <- rms_radius(xy)
  list(
    xy = xy,
    original_rms = scale_value,
    achieved_rms = achieved_rms,
    axis_ratio = can$axis_ratio,
    sign_ambiguous = can$sign_ambiguous
  )
}
