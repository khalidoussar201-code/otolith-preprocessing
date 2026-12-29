# Project authors: Omar Ben Cherif and Khalid Oussar

# ShapeR's published/documented procedure uses a weighted 3-point circular
# moving average: 0.25*previous + 0.50*current + 0.25*next. The requested
# 100/150/200/400/700 values are iteration counts, not percentages. This function
# applies exactly n_iterations updates to an already equally spaced closed contour.
shapeR_weighted_smoothing <- function(xy, n_iterations) {
  out <- as.matrix(xy)
  n <- nrow(out)
  n_iterations <- as.integer(n_iterations)
  if (
    n < 3L || is.na(n_iterations) || n_iterations < 0L || any(!is.finite(out))
  ) {
    stop("Invalid contour or smoothing iteration count")
  }
  if (n_iterations == 0L) {
    return(out)
  }
  for (iter in seq_len(n_iterations)) {
    previous <- out[c(n, seq_len(n - 1L)), , drop = FALSE]
    following <- out[c(2L:n, 1L), , drop = FALSE]
    out <- 0.50 * out + 0.25 * previous + 0.25 * following
  }
  colnames(out) <- c("x", "y")
  out
}

build_smoothing_features <- function(
  manifest,
  cfg,
  ids,
  levels_n,
  scale_modes,
  harmonics,
  point_count
) {
  condition_names <- unlist(
    lapply(scale_modes, function(mode) {
      paste0("shapeR_n", levels_n, "_", mode)
    }),
    use.names = FALSE
  )
  feature_names <- unlist(
    lapply(seq_len(harmonics), function(h) {
      paste0(c("a", "b", "c", "d"), "_h", sprintf("%02d", h))
    }),
    use.names = FALSE
  )
  X_by_condition <- setNames(
    lapply(condition_names, function(x) {
      matrix(NA_real_, nrow = length(ids), ncol = length(feature_names))
    }),
    condition_names
  )
  qc_rows <- vector("list", length(ids) * length(levels_n))
  qci <- 0L

  calibrated <- manifest_calibration(manifest, cfg)$enabled
  message(
    "Preparing raw contours with ShapeR-style smoothing levels: ",
    paste(levels_n, collapse = ", "),
    " iterations"
  )
  for (i in seq_along(ids)) {
    raw <- read_specimen_xy(manifest, i, cfg, calibrated)
    # Match the primary experiment's canonical orientation, phase, point count,
    # and centering before applying the smoothing sensitivity levels.
    can <- canonicalize_contour(clean_open_contour(raw))
    base <- resample_closed(can$xy, point_count)
    base <- sweep(base, 2L, colMeans(base), "-")
    base_rms <- rms_radius(base)
    base_geom <- polygon_geometry(base)
    for (n_iter in levels_n) {
      sm <- shapeR_weighted_smoothing(base, n_iter)
      sm_rms <- rms_radius(sm)
      geom <- polygon_geometry(sm)
      disp <- contour_displacement(base, sm)
      qci <- qci + 1L
      qc_rows[[qci]] <- data.frame(
        specimen_id = ids[i],
        smoothing_iterations = n_iter,
        calibrated_coordinates = calibrated,
        original_rms_radius = base_rms,
        smoothed_rms_radius = sm_rms,
        area_change_vs_unsmoothed = geom$area /
          max(base_geom$area, .Machine$double.eps) -
          1,
        perimeter_change_vs_unsmoothed = geom$perimeter /
          max(base_geom$perimeter, .Machine$double.eps) -
          1,
        mean_point_displacement = disp["mean_displacement"],
        q95_point_displacement = disp["q95_displacement"],
        max_point_displacement = disp["max_displacement"],
        stringsAsFactors = FALSE
      )
      for (mode in scale_modes) {
        z <- sm
        if (mode == "shape_only") {
          z <- z / sm_rms
        }
        cname <- paste0("shapeR_n", n_iter, "_", mode)
        X_by_condition[[cname]][i, ] <- as.numeric(t(polygon_efd(z, harmonics)))
      }
    }
    if (i %% 250L == 0L || i == length(ids)) {
      message("Prepared ", i, " / ", length(ids), " specimens")
    }
  }
  names(qc_rows) <- NULL
  qc <- do.call(rbind, qc_rows)
  if (
    any(
      !is.finite(as.matrix(qc[, c(
        "area_change_vs_unsmoothed",
        "perimeter_change_vs_unsmoothed",
        "mean_point_displacement"
      )]))
    ) ||
      any(vapply(X_by_condition, function(x) any(!is.finite(x)), logical(1)))
  ) {
    stop(
      "Non-finite geometry or EFD value; inspect raw contours before classification"
    )
  }
  list(features = X_by_condition, qc = qc)
}
