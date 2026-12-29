# Project authors: Omar Ben Cherif and Khalid Oussar

# Segment-length-weighted elliptic Fourier coefficients for a closed polygon.
# Convention: x(t)=sum[a_n cos(2*pi*n*t/T)+b_n sin(...)], and likewise y(c_n,d_n).
# Coordinates are centered and phase/orientation-aligned before this function.
polygon_efd <- function(xy, harmonics = 20L) {
  xy <- clean_open_contour(xy)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  delta <- diff(closed)
  dt <- sqrt(rowSums(delta^2))
  keep <- is.finite(dt) & dt > 1e-12
  delta <- delta[keep, , drop = FALSE]
  dt <- dt[keep]
  starts <- c(0, head(cumsum(dt), -1L))
  ends <- cumsum(dt)
  total <- sum(dt)
  if (!is.finite(total) || total <= 0) {
    stop("EFD requires positive perimeter")
  }
  out <- matrix(
    NA_real_,
    nrow = as.integer(harmonics),
    ncol = 4L,
    dimnames = list(NULL, c("a", "b", "c", "d"))
  )
  slope_x <- delta[, 1L] / dt
  slope_y <- delta[, 2L] / dt
  for (h in seq_len(as.integer(harmonics))) {
    w0 <- 2 * pi * h * starts / total
    w1 <- 2 * pi * h * ends / total
    fac <- total / (2 * pi^2 * h^2)
    out[h, "a"] <- fac * sum(slope_x * (cos(w1) - cos(w0)))
    out[h, "b"] <- fac * sum(slope_x * (sin(w1) - sin(w0)))
    out[h, "c"] <- fac * sum(slope_y * (cos(w1) - cos(w0)))
    out[h, "d"] <- fac * sum(slope_y * (sin(w1) - sin(w0)))
  }
  out
}

efd_wide_row <- function(specimen_id, pipeline, xy, harmonics) {
  z <- polygon_efd(xy, harmonics)
  vals <- as.vector(t(z))
  nm <- unlist(lapply(seq_len(harmonics), function(h) {
    paste0(c("a", "b", "c", "d"), "_h", sprintf("%02d", h))
  }))
  d <- as.data.frame(as.list(vals), check.names = FALSE)
  names(d) <- nm
  d$specimen_id <- specimen_id
  d$pipeline <- pipeline
  d[, c("specimen_id", "pipeline", nm), drop = FALSE]
}

efd_long <- function(specimen_id, pipeline, xy, harmonics) {
  z <- polygon_efd(xy, harmonics)
  data.frame(
    specimen_id = specimen_id,
    pipeline = pipeline,
    harmonic = rep(seq_len(harmonics), each = 4L),
    coefficient = rep(c("a", "b", "c", "d"), times = harmonics),
    value = as.vector(t(z)),
    stringsAsFactors = FALSE
  )
}
