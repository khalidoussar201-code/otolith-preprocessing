# Project authors: Omar Ben Cherif and Khalid Oussar

build_specimen_results <- function(manifest, cfg, root, calibrated) {
  ids <- as.character(manifest[[cfg$specimen_id_col]])
  all_contours <- list()
  qc <- list()
  efd_w <- list()
  efd_l <- list()
  failures <- list()
  tracker <- progress_tracker(
    length(ids),
    "contour/features",
    as.numeric(cfg$progress_interval_seconds %||% 5)
  )
  for (i in seq_len(nrow(manifest))) {
    id <- ids[i]
    tryCatch(
      {
        raw <- read_specimen_xy(manifest, i, cfg, calibrated)
        conditions <- lapply(PIPELINES, function(nm) {
          prepare_condition(
            raw,
            nm %in% c("smoothed_scale_retained", "smoothed_shape_only"),
            nm %in% c("shape_only", "smoothed_shape_only"),
            cfg
          )
        })
        names(conditions) <- PIPELINES
        base <- conditions[[PIPELINES[1L]]]$xy
        for (nm in PIPELINES) {
          z <- conditions[[nm]]
          xy <- z$xy
          g <- polygon_geometry(xy)
          delta <- contour_displacement(base, xy)
          row <- data.frame(
            specimen_id = id,
            pipeline = nm,
            original_rms_radius = z$original_rms,
            achieved_rms_radius = z$achieved_rms,
            pca_axis_ratio = z$axis_ratio,
            pca_sign_ambiguous = z$sign_ambiguous,
            normalized_scale_check = if (
              nm %in% c("shape_only", "smoothed_shape_only")
            ) {
              abs(z$achieved_rms - 1)
            } else {
              NA_real_
            },
            area_change_vs_baseline = g$area /
              max(polygon_geometry(base)$area, .Machine$double.eps) -
              1,
            perimeter_change_vs_baseline = g$perimeter /
              max(polygon_geometry(base)$perimeter, .Machine$double.eps) -
              1,
            mean_point_displacement_vs_baseline = delta["mean_displacement"],
            q95_point_displacement_vs_baseline = delta["q95_displacement"],
            max_point_displacement_vs_baseline = delta["max_displacement"],
            self_intersection_checked = nm %in% c(PIPELINES[1L], PIPELINES[2L]),
            self_intersection = if (nm %in% c(PIPELINES[1L], PIPELINES[2L])) {
              self_intersects(xy)
            } else {
              NA
            },
            stringsAsFactors = FALSE
          )
          row <- cbind(row, g)
          qc[[length(qc) + 1L]] <- row
          pts <- data.frame(
            specimen_id = id,
            pipeline = nm,
            point_index = seq_len(nrow(xy)),
            x = xy[, 1L],
            y = xy[, 2L],
            stringsAsFactors = FALSE
          )
          all_contours[[length(all_contours) + 1L]] <- pts
          efd_w[[length(efd_w) + 1L]] <- efd_wide_row(id, nm, xy, cfg$harmonics)
          efd_l[[length(efd_l) + 1L]] <- efd_long(id, nm, xy, cfg$harmonics)
        }
      },
      error = function(e) {
        failures[[length(failures) + 1L]] <<- data.frame(
          specimen_id = id,
          contour_path = manifest[[cfg$contour_path_col]][i],
          stage = "contour_processing",
          reason = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )
    tracker$tick(detail = paste0("current=", ids[i]))
  }
  tracker$finish("contour/features completed")
  list(
    contours = if (length(all_contours)) {
      do.call(rbind, all_contours)
    } else {
      data.frame()
    },
    qc = if (length(qc)) do.call(rbind, qc) else data.frame(),
    efd_wide = if (length(efd_w)) do.call(rbind, efd_w) else data.frame(),
    efd_long = if (length(efd_l)) do.call(rbind, efd_l) else data.frame(),
    failures = if (length(failures)) do.call(rbind, failures) else data.frame()
  )
}
