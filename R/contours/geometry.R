# Project authors: Omar Ben Cherif and Khalid Oussar

polygon_geometry <- function(xy) {
  x <- xy[, 1L]
  y <- xy[, 2L]
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  perimeter <- sum(sqrt(rowSums(diff(closed)^2)))
  area <- abs(signed_area(xy))
  centroid <- colMeans(xy)
  centered <- sweep(xy, 2L, centroid, "-")
  bbox_w <- diff(range(x))
  bbox_h <- diff(range(y))
  data.frame(
    n_points = nrow(xy),
    centroid_x = centroid[1L],
    centroid_y = centroid[2L],
    area = area,
    perimeter = perimeter,
    bbox_width = bbox_w,
    bbox_height = bbox_h,
    aspect_ratio = bbox_w / max(bbox_h, .Machine$double.eps),
    rms_radius = sqrt(mean(rowSums(centered^2))),
    stringsAsFactors = FALSE
  )
}

self_intersects <- function(xy, tol = 1e-12) {
  # O(n^2) exact segment check, vectorized over candidate segments for each edge.
  n <- nrow(xy)
  if (n < 4L) {
    return(FALSE)
  }
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  for (i in seq_len(n)) {
    if (i + 2L > n) {
      next
    }
    j <- seq.int(i + 2L, n)
    j <- j[!(i == 1L & j == n)]
    if (!length(j)) {
      next
    }
    a <- closed[i, ]
    b <- closed[i + 1L, ]
    c1 <- closed[j, , drop = FALSE]
    d1 <- closed[j + 1L, , drop = FALSE]
    bbox <- pmax(pmin(a[1L], b[1L]), pmin(c1[, 1L], d1[, 1L])) <=
      pmin(pmax(a[1L], b[1L]), pmax(c1[, 1L], d1[, 1L])) + tol &
      pmax(pmin(a[2L], b[2L]), pmin(c1[, 2L], d1[, 2L])) <=
        pmin(pmax(a[2L], b[2L]), pmax(c1[, 2L], d1[, 2L])) + tol
    if (!any(bbox)) {
      next
    }
    c1 <- c1[bbox, , drop = FALSE]
    d1 <- d1[bbox, , drop = FALSE]
    cross <- function(u, v, w) {
      (v[1L] - u[1L]) * (w[, 2L] - u[2L]) - (v[2L] - u[2L]) * (w[, 1L] - u[1L])
    }
    o1 <- cross(a, b, c1)
    o2 <- cross(a, b, d1)
    # Each candidate row represents its own segment.
    direction <- d1 - c1
    side <- function(point) {
      direction[, 1L] *
        (point[2L] - c1[, 2L]) -
        direction[, 2L] * (point[1L] - c1[, 1L])
    }
    o3 <- side(a)
    o4 <- side(b)
    if (any(o1 * o2 < -tol & o3 * o4 < -tol)) return(TRUE)
  }
  FALSE
}

contour_displacement <- function(base, other) {
  d <- sqrt(rowSums((base - other)^2))
  c(
    mean_displacement = mean(d),
    q95_displacement = unname(stats::quantile(d, .95)),
    max_displacement = max(d)
  )
}
