# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# QC visualisation and tabular exports
# -----------------------------------------------------------------------------
plot_mask_explicit <- function(mask, main = "Selected binary mask") {
  nr <- nrow(mask)
  nc <- ncol(mask)
  image(
    x = seq_len(nc), y = seq_len(nr), z = t(mask[nr:1, , drop = FALSE]),
    col = c("black", "white"), axes = FALSE, asp = 1, useRaster = TRUE,
    main = main, xlab = "", ylab = ""
  )
  box()
}

write_qc_preview <- function(path, gray, candidate, normalized, status, title_id) {
  png(path, width = 1800, height = 950, res = 150)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 3), mar = c(3, 3, 3, 1))
  plot(gray)
  title(main = paste(title_id, "|", status))
  lines(candidate$contour_smoothed[, 1], candidate$contour_smoothed[, 2], col = "red", lwd = 2)
  plot_mask_explicit(candidate$mask, paste("Mask |", candidate$method))
  plot(normalized$contour[, 1], normalized$contour[, 2], type = "l", asp = 1,
       col = "navy", lwd = 2,
       main = paste("Normalized contour (", normalized$orientation, ")", sep = ""),
       xlab = "normalized x", ylab = "normalized y")
}

# Dedicated two-panel visual QC preview. The left panel uses the original
# grayscale image with the selected extracted contour overlaid; the right panel
# visualizes the exact same normalized coordinates written to CSV. The long PCA
# axis is vertical when CONFIG$normalize_orientation is "vertical".
write_normalized_contour_preview <- function(path, gray, candidate, normalized, status, title_id) {
    xy <- normalized$contour
    # Reproduce the original script's plot(x, -y) display convention without
    # changing the normalized CSV coordinates or applying a data reflection.
    display_xy <- cbind(xy[, 1], -xy[, 2])
    axis_limit <- max(abs(display_xy)) * 1.15
  axis_limit <- max(axis_limit, 1.10)
  png(path, width = 2200, height = 1150, res = 150)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(5.8, 4.8, 4.6, 1.2), las = 1)

  # Left: image-space verification of the selected biological boundary.
  plot(gray)
  title(
    main = paste(title_id, "| Original image + selected contour"),
    sub = paste("Status:", status, "| Method:", candidate$method),
    col.main = "white", col.sub = "white"
  )
  lines(candidate$contour_smoothed[, 1], candidate$contour_smoothed[, 2], col = "#D7301F", lwd = 3)
  legend(
    "bottomleft", legend = "Selected extracted contour", col = "#D7301F",
    lty = 1, lwd = 3, bty = "n", cex = 0.85, text.col = "white"
  )

  # Right: shape-space verification of the normalized contour exported to CSV.
  plot(
    display_xy[, 1], display_xy[, 2], type = "n", asp = 1,
    xlim = c(-axis_limit, axis_limit), ylim = c(-axis_limit, axis_limit),
    xlab = "Normalized x", ylab = "-Normalized y (original display convention)",
    main = paste(title_id, "| Normalized contour"),
    sub = paste0(
      "Alignment: ", normalized$alignment_mode,
      " | Side: ", normalized$otolith_side,
      " | Reflection: ", normalized$reflection_mode,
      " | Unit RMS radius"
    )
  )
  abline(h = 0, v = 0, col = "grey75", lty = 3, lwd = 1)
  pca_aligned <- normalized$alignment_mode %in% c("pca_vertical", "pca_horizontal")
  if (identical(normalized$orientation, "vertical")) {
    abline(v = 0, col = "#6A5ACD", lty = 2, lwd = 2)
  } else if (identical(normalized$orientation, "horizontal")) {
    abline(h = 0, col = "#6A5ACD", lty = 2, lwd = 2)
  }
  lines(display_xy[, 1], display_xy[, 2], col = "#08306B", lwd = 3)
  points(0, 0, pch = 16, col = "#B2182B", cex = 1.15)
  if (pca_aligned) {
    major_coordinate <- if (identical(normalized$orientation, "vertical")) display_xy[, 2] else display_xy[, 1]
    positive_end <- which.max(major_coordinate)
    negative_end <- which.min(major_coordinate)
    points(display_xy[c(positive_end, negative_end), 1], display_xy[c(positive_end, negative_end), 2],
           pch = 21, bg = "white", col = "#08306B", cex = 1.1)
    legend(
      "topright",
      legend = c("Normalized outline", "Centroid", "Major-axis direction"),
      col = c("#08306B", "#B2182B", "#6A5ACD"),
      lty = c(1, NA, 2), pch = c(NA, 16, NA), lwd = c(3, NA, 2),
      bty = "n", cex = 0.85
    )
  } else {
    legend(
      "topright", legend = c("Normalized outline", "Centroid"),
      col = c("#08306B", "#B2182B"), lty = c(1, NA), pch = c(NA, 16),
      lwd = c(3, NA), bty = "n", cex = 0.85
    )
  }
  box(col = "grey45")
  invisible(TRUE)
}

export_efd <- function(normalized_contour, path, cfg) {
  if (!isTRUE(cfg$compute_efd) || !requireNamespace("Momocs", quietly = TRUE)) return(FALSE)
  ef <- tryCatch(
    Momocs::efourier(as.matrix(normalized_contour), nb.h = cfg$efd_harmonics, norm = FALSE, smooth.it = 0),
    error = function(e) NULL
  )
  if (is.null(ef)) return(FALSE)
  coefficients <- unlist(ef[c("an", "bn", "cn", "dn")])
  if (!length(coefficients)) return(FALSE)
  write.csv(as.data.frame(as.list(coefficients)), path, row.names = FALSE)
  TRUE
}
