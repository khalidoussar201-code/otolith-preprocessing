# Project authors: Omar Ben Cherif and Khalid Oussar

read_manifest <- function(path, cfg) {
  m <- utils::read.csv(
    path,
    colClasses = "character",
    check.names = FALSE,
    na.strings = c("", "NA")
  )
  if (cfg$group_id_col %in% names(m)) {
    m[[cfg$group_id_col]] <- trimws(m[[cfg$group_id_col]])
  }
  m
}

manifest_calibration <- function(m, cfg) {
  cols <- c(
    cfg$pixel_size_x_col,
    cfg$pixel_size_y_col,
    cfg$calibration_unit_col
  )
  pixels <- list(enabled = FALSE, unit = "pixels")
  if (!nrow(m) || length(cols) != 3L || !all(cols %in% names(m))) {
    return(pixels)
  }
  units <- unique(trimws(as.character(m[[cols[3L]]])))
  if (length(units) != 1L || is.na(units) || !nzchar(units)) {
    return(pixels)
  }
  for (col in cols[1:2]) {
    sizes <- suppressWarnings(as.numeric(m[[col]]))
    if (any(!is.finite(sizes) | sizes <= 0)) return(pixels)
  }
  list(enabled = TRUE, unit = units)
}

read_specimen_xy <- function(manifest, i, cfg, calibrated) {
  xy <- read_xy(manifest[[cfg$contour_path_col]][i])
  if (calibrated) {
    xy[, 1L] <- xy[, 1L] * as.numeric(manifest[[cfg$pixel_size_x_col]][i])
    xy[, 2L] <- xy[, 2L] * as.numeric(manifest[[cfg$pixel_size_y_col]][i])
  }
  xy
}
