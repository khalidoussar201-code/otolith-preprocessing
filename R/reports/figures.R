# Project authors: Omar Ben Cherif and Khalid Oussar

plot_geometry_qc <- function(qc, figures_dir) {
  png(
    file.path(figures_dir, "contour_geometry_changes.png"),
    width = 1400,
    height = 900,
    res = 140
  )
  par(mfrow = c(2, 2), mar = c(5, 4, 3, 1))
  for (v in c(
    "area_change_vs_baseline",
    "perimeter_change_vs_baseline",
    "mean_point_displacement_vs_baseline",
    "max_point_displacement_vs_baseline"
  )) {
    boxplot(
      qc[[v]] ~ factor(qc$pipeline, levels = PIPELINES),
      las = 2,
      ylab = v,
      xlab = "Pipeline",
      main = v,
      outline = FALSE
    )
    abline(h = 0, col = "firebrick", lty = 2)
  }
  dev.off()
  shape <- qc[
    qc$pipeline %in% c("shape_only", "smoothed_shape_only"),
    ,
    drop = FALSE
  ]
  png(
    file.path(figures_dir, "scale_normalization_checks.png"),
    width = 1200,
    height = 800,
    res = 140
  )
  plot(
    seq_len(nrow(shape)),
    shape$achieved_rms_radius,
    pch = 16,
    cex = .55,
    xlab = "Shape-only specimen rows",
    ylab = "Achieved RMS radius",
    main = "RMS-radius normalization check"
  )
  abline(h = 1, col = "firebrick", lty = 2, lwd = 2)
  dev.off()
}

write_contour_overlay_pdf <- function(
  contours,
  manifest,
  cfg,
  path,
  max_examples = 12L
) {
  ids <- unique(contours$specimen_id)
  if (!length(ids)) {
    return(FALSE)
  }
  set.seed(cfg$random_seed)
  population_by_id <- setNames(
    as.character(manifest[[cfg$population_col]]),
    as.character(manifest[[cfg$specimen_id_col]])
  )
  by_population <- split(ids, population_by_id[ids])
  quota <- max(1L, ceiling(max_examples / length(by_population)))
  ids <- unlist(
    lapply(by_population, function(z) sample(z, min(length(z), quota))),
    use.names = FALSE
  )
  if (length(ids) > max_examples) {
    ids <- sample(ids, max_examples)
  }
  pdf(path, width = 8.2, height = 6.2, onefile = TRUE)
  for (id in ids) {
    d <- contours[contours$specimen_id == id, , drop = FALSE]
    a <- d[d$pipeline == PIPELINES[1L], ]
    b <- d[d$pipeline == PIPELINES[2L], ]
    lim <- range(c(a$x, a$y, b$x, b$y))
    pad <- diff(lim) * .1
    if (!is.finite(pad) || pad == 0) {
      pad <- 1
    }
    plot(
      a$x,
      a$y,
      type = "l",
      asp = 1,
      col = "#2166AC",
      lwd = 2,
      xlim = range(c(a$x, b$x)) + c(-pad, pad),
      ylim = range(c(a$y, b$y)) + c(-pad, pad),
      xlab = "x (calibrated unit if complete calibration is available; otherwise pixels)",
      ylab = "y",
      main = paste("Baseline vs periodic smoothing -", id)
    )
    lines(b$x, b$y, col = "#B2182B", lwd = 2, lty = 2)
    legend(
      "topright",
      c("Baseline", "Smoothed"),
      col = c("#2166AC", "#B2182B"),
      lty = c(1, 2),
      bty = "n"
    )
    mtext(
      "Contour-only comparison; source image was not supplied to the downstream experiment.",
      side = 1,
      line = 4,
      cex = .7
    )
  }
  dev.off()
  TRUE
}

write_classification_figures <- function(cl, figs) {
  png(
    file.path(figs, "balanced_accuracy_comparison.png"),
    width = 1200,
    height = 800,
    res = 140
  )
  m <- cl$summary$balanced_accuracy
  names(m) <- cl$summary$pipeline
  barplot(
    m[PIPELINES],
    ylim = c(0, 1),
    las = 2,
    col = c("#4C78A8", "#F58518", "#54A24B", "#E45756"),
    ylab = "Balanced accuracy",
    main = "Repeated grouped out-of-fold performance"
  )
  dev.off()
  classes <- unique(cl$class_specific$population)
  png(
    file.path(figs, "class_specific_performance.png"),
    width = 1400,
    height = 850,
    res = 140
  )
  mat <- xtabs(recall_mean ~ population + pipeline, data = cl$class_specific)
  barplot(
    mat,
    beside = TRUE,
    ylim = c(0, 1),
    las = 2,
    col = seq_len(nrow(mat)),
    ylab = "Recall",
    main = "Mean class-specific recall"
  )
  legend(
    "topright",
    legend = rownames(mat),
    fill = seq_len(nrow(mat)),
    bty = "n",
    cex = .8
  )
  dev.off()
  cm <- cl$confusion
  pooled <- aggregate(
    n ~ pipeline + population_true + population_predicted,
    cm,
    sum
  )
  png(
    file.path(figs, "confusion_matrix_panels.png"),
    width = 1400,
    height = 1000,
    res = 140
  )
  par(mfrow = c(2, 2), mar = c(7, 7, 3, 1))
  for (p in PIPELINES) {
    z <- pooled[pooled$pipeline == p, ]
    cls <- sort(unique(c(z$population_true, z$population_predicted)))
    m <- matrix(0, length(cls), length(cls), dimnames = list(cls, cls))
    for (i in seq_len(nrow(z))) {
      m[z$population_true[i], z$population_predicted[i]] <- z$n[i]
    }
    image(
      seq_along(cls),
      seq_along(cls),
      t(m[nrow(m):1, , drop = FALSE]),
      axes = FALSE,
      col = grDevices::heat.colors(30),
      main = p,
      xlab = "Predicted",
      ylab = "Observed"
    )
    axis(1, at = seq_along(cls), labels = cls, las = 2, cex.axis = .7)
    axis(2, at = seq_along(cls), labels = rev(cls), las = 2, cex.axis = .7)
  }
  dev.off()
}
