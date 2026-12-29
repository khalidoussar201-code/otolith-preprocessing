# Project authors: Omar Ben Cherif and Khalid Oussar

# ============================================================================
# contour_extraction_parallel_v4_2_vertical.R
# Robust, performance-oriented, and cross-platform parallel otolith contour
# extraction for morphometrics
#
# Designed for the SEANOE otolith-image workflow and the defect cases reviewed
# in contoure_defact.zip. The pipeline uses a fast global stage first and only
# invokes local adaptive thresholding or watershed on uncertain images.
#
# Main protections:
#   * Bright-foreground only, ROI-edge rejection, and strict maximum area stop
#     selection of the dark background rectangle.
#   * Vectorized component features replace expensive full-image scans per
#     particle. Full masks and contours are created only for short-listed
#     candidates.
#   * A high-threshold core anchors lower-threshold candidates, so the outer
#     rim can be recovered without attaching unrelated bright debris.
#   * An independent blurred bright-object support mask hard-rejects detached
#     background components and inner bright islands before contour extraction.
#   * Selected masks are repaired only when a conservative repair improves QC
#     and changes area by less than a configured tolerance. Enclosed holes may
#     be filled, but convex-hull filling is avoided so real notches/lobes remain.
#   * The exported contour uses adaptive feature-preserving regularization:
#     high-frequency stair steps and isolated spikes are reduced on the
#     perimeter-resampled curve, while persistent coarse-scale curvature is
#     protected and displacement/area/landmark guards can reject the smoothing.
#   * Contour topology, self-intersection, jump, radial-spike, hull-ratio,
#     neighbor-competition, and orientation-ambiguity diagnostics drive an
#     accepted/review/rejected decision.
#   * Each run exports image-, candidate-, parameter-, and timing-level data
#     for subsequent threshold/parameter optimization and manual labelling.
#
# Required package: EBImage (Bioconductor)
# Optional package: Momocs (elliptic Fourier descriptor export)
# ============================================================================

suppressPackageStartupMessages({
  if (!requireNamespace("EBImage", quietly = TRUE)) {
    stop("EBImage is required. Install it with: BiocManager::install('EBImage')")
  }
  if (!requireNamespace("future", quietly = TRUE) || !requireNamespace("future.apply", quietly = TRUE)) {
    stop(
      "Parallel execution requires future and future.apply. Install once with: ",
      "install.packages(c('future', 'future.apply'))"
    )
  }
})

# -----------------------------------------------------------------------------
# Project locations
# -----------------------------------------------------------------------------
if (!exists("project_path")) {
  if (interactive() && requireNamespace("tcltk", quietly = TRUE)) {
    project_path <- tcltk::tk_choose.dir(caption = "Select PROJECT ROOT folder")
  } else {
    project_path <- getwd()
  }
}
if (is.null(project_path) || length(project_path) != 1L || is.na(project_path) || project_path == "") {
  stop("No project folder selected.")
}

resources_folder <- file.path(project_path, "Resources")
# Per-image outputs are stored as Results/Contours/<population>/<format>/<result_type>/.
# Every per-image file retains the original source-image filename stem; folders
# distinguish raw, selected, normalized, diagnostic, and visualization products.
output_folder <- file.path(project_path, "Results", "Contours")
