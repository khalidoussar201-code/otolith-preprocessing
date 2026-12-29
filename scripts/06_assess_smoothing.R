# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 6: compare ShapeR-style contour smoothing iteration levels.
# Run from the opened .Rproj after a successful primary run:
#   source("scripts/06_assess_smoothing.R")
# This script reads the active final-combination manifest, raw contour files, and saved CV folds.
# It does not modify images, metadata, the primary results, or the project config.

.find_smoothing_project_root <- function() {
  candidates <- c(getwd())
  frames <- sys.frames()
  if (length(frames)) {
    ofiles <- vapply(
      frames,
      function(fr) {
        if (is.null(fr$ofile)) "" else as.character(fr$ofile)[1L]
      },
      character(1)
    )
    ofiles <- ofiles[nzchar(ofiles)]
    for (f in ofiles) {
      f <- if (grepl("^(/|[A-Za-z]:[/\\\\])", f)) f else file.path(getwd(), f)
      f <- normalizePath(f, winslash = "/", mustWork = FALSE)
      candidates <- c(candidates, dirname(dirname(f)))
    }
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    f <- normalizePath(
      sub("^--file=", "", file_arg[1L]),
      winslash = "/",
      mustWork = FALSE
    )
    candidates <- c(candidates, dirname(dirname(f)))
  }
  candidates <- unique(normalizePath(
    candidates,
    winslash = "/",
    mustWork = FALSE
  ))
  for (p in candidates) {
    if (
      file.exists(file.path(p, "config", "analysis_config.yml")) &&
        file.exists(file.path(p, "R", "load_benchmark.R"))
    ) {
      return(p)
    }
  }
  stop(
    "Open the otolith-preprocessing-benchmark.Rproj and run this script from the project, or set the working directory to the project root."
  )
}

.smoothing_project_root <- .find_smoothing_project_root()
source(
  file.path(.smoothing_project_root, "R", "load_benchmark.R"),
  local = .GlobalEnv
)
if ("--self-test" %in% commandArgs(trailingOnly = TRUE)) {
  xy <- cbind(
    cos(seq(0, 2 * pi, length.out = 257L)[-257L]),
    sin(seq(0, 2 * pi, length.out = 257L)[-257L])
  )
  stopifnot(isTRUE(all.equal(shapeR_weighted_smoothing(xy, 0L), xy)))
  stopifnot(nrow(shapeR_weighted_smoothing(xy, 100L)) == nrow(xy))
  stopifnot(
    max(abs(shapeR_weighted_smoothing(xy, 100L))) <= max(abs(xy)) + 1e-10
  )
  cat(
    "PASS: ShapeR-style periodic smoother syntax and synthetic geometry checks. No study data were read.\n"
  )
} else {
  run_smoothing_analysis(.smoothing_project_root)
}
