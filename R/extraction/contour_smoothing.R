# Project authors: Omar Ben Cherif and Khalid Oussar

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
