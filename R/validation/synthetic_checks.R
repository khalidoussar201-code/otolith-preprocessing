# Project authors: Omar Ben Cherif and Khalid Oussar

run_synthetic_tests <- function(cfg, out_dir) {
  ensure_dir(out_dir)
  t <- seq(0, 2 * pi, length.out = 513L)[-513L]
  r <- 1 + .12 * cos(3 * t) + .045 * sin(5 * t) + .025 * cos(7 * t)
  base <- cbind(2.2 * r * cos(t), 1.25 * r * sin(t))
  transformed <- base[c(87:512, 1:86), , drop = FALSE]
  angle <- .71
  rot <- matrix(
    c(cos(angle), -sin(angle), sin(angle), cos(angle)),
    2L,
    byrow = TRUE
  )
  transformed <- sweep(transformed %*% rot, 2L, c(83, -41), "+")
  reverse_start <- transformed[nrow(transformed):1L, , drop = FALSE]
  a <- prepare_condition(base, FALSE, FALSE, cfg)
  b <- prepare_condition(transformed, FALSE, FALSE, cfg)
  c0 <- prepare_condition(
    base * 3.7 + matrix(c(10, 4), nrow(base), 2L, byrow = TRUE),
    FALSE,
    FALSE,
    cfg
  )
  d <- prepare_condition(base, FALSE, TRUE, cfg)
  e <- prepare_condition(base * 3.7, FALSE, TRUE, cfg)
  f <- prepare_condition(reverse_start, FALSE, FALSE, cfg)
  raw_efd <- polygon_efd(a$xy, cfg$harmonics)
  scaled_efd <- polygon_efd(c0$xy, cfg$harmonics)
  shape_efd <- polygon_efd(d$xy, cfg$harmonics)
  shape_scaled_efd <- polygon_efd(e$xy, cfg$harmonics)
  smooth <- prepare_condition(base, TRUE, FALSE, cfg)
  simple_polygon <- rbind(c(0, 0), c(2, 0), c(2, 1), c(0, 1))
  bow_tie <- rbind(c(0, 0), c(1, 1), c(0, 1), c(1, 0))
  test <- data.frame(
    test = c(
      "translation_rotation_phase_invariance",
      "traversal_reversal_invariance",
      "scale_retaining_efd_scales_linearly",
      "shape_only_efd_scale_invariance",
      "rms_normalization_equals_one",
      "no_double_normalization_scale_kept",
      "periodic_smoothing_changes_geometry",
      "fixed_point_and_harmonic_dimensions",
      "simple_polygon_passes_intersection_check",
      "bow_tie_fails_intersection_check"
    ),
    passed = c(
      max(abs(a$xy - b$xy)) < 1e-7,
      max(abs(a$xy - f$xy)) < 1e-7,
      max(abs(scaled_efd - 3.7 * raw_efd)) < 1e-7,
      max(abs(shape_efd - shape_scaled_efd)) < 1e-7,
      abs(d$achieved_rms - 1) < 1e-10,
      abs(a$achieved_rms - 1) > 0.1,
      max(abs(a$xy - smooth$xy)) > 1e-5,
      nrow(a$xy) == cfg$point_count &&
        nrow(raw_efd) == cfg$harmonics &&
        ncol(raw_efd) == 4L,
      !self_intersects(simple_polygon),
      self_intersects(bow_tie)
    ),
    details = c(
      sprintf("max canonical-coordinate delta=%g", max(abs(a$xy - b$xy))),
      sprintf("max reversed-traversal delta=%g", max(abs(a$xy - f$xy))),
      sprintf(
        "max EFD scaling residual=%g",
        max(abs(scaled_efd - 3.7 * raw_efd))
      ),
      sprintf(
        "max normalized EFD residual=%g",
        max(abs(shape_efd - shape_scaled_efd))
      ),
      sprintf("normalized RMS=%0.12f", d$achieved_rms),
      sprintf("retained RMS=%0.6f", a$achieved_rms),
      sprintf("max smoothed coordinate change=%g", max(abs(a$xy - smooth$xy))),
      sprintf(
        "points=%d; harmonics=%d; coefficients/harmonic=%d",
        nrow(a$xy),
        nrow(raw_efd),
        ncol(raw_efd)
      ),
      "simple rectangle",
      "crossing diagonals"
    ),
    stringsAsFactors = FALSE
  )
  write_csv(test, file.path(out_dir, "synthetic_self_test_results.csv"))
  if (!all(test$passed)) {
    stop("One or more synthetic numerical checks failed")
  }
  test
}
