# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 2: run the audited extraction code on staged copies only.
# Run from the opened .Rproj: source("scripts/02_extract_contours.R")
if (!requireNamespace("EBImage", quietly = TRUE)) {
  stop("Install EBImage first; see README.md")
}
if (
  !requireNamespace("future", quietly = TRUE) ||
    !requireNamespace("future.apply", quietly = TRUE)
) {
  stop("Install future and future.apply first; see README.md")
}
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
source(file.path(root, "R", "support", "parallel.R"), local = FALSE)
parallel_info <- parallel_worker_count(cfg)
message(sprintf(
  "[contour extraction] requested=%d, detected logical cores=%d, reserved=%d, workers used=%d",
  parallel_info$requested,
  parallel_info$detected_logical,
  parallel_info$reserved_logical,
  parallel_info$used
))
extract_project <- normalizePath(
  file.path(root, cfg$extraction_project_dir),
  winslash = "/",
  mustWork = TRUE
)
resource <- file.path(extract_project, "Resources")
if (
  !dir.exists(resource) ||
    !length(list.files(
      resource,
      pattern = "\\.(jpg|jpeg|png|tif|tiff)$",
      recursive = TRUE,
      ignore.case = TRUE
    ))
) {
  stop("Run Stage 1 first; no staged images found under ", resource)
}
script <- file.path(root, cfg$source_extraction_script)
if (!file.exists(script)) {
  stop("Audited extraction script missing: ", script)
}
out <- file.path(extract_project, "Results", "Contours")
if (
  dir.exists(out) &&
    length(list.files(out, recursive = TRUE, all.files = TRUE, no.. = TRUE))
) {
  stop(
    "Extraction outputs already exist. To avoid overwriting, archive/remove only this generated staged output folder before rerunning: ",
    out
  )
}
env <- new.env(parent = globalenv())
env$project_path <- extract_project
env$OTOLITH_WORKERS <- as.character(parallel_info$used)
env$OTOLITH_RESERVE_LOGICAL_CORES <- as.character(
  parallel_info$reserved_logical
)
Sys.setenv(OTOLITH_WORKERS = as.character(parallel_info$used))
Sys.setenv(
  OTOLITH_RESERVE_LOGICAL_CORES = as.character(parallel_info$reserved_logical)
)
message(
  "Running original extraction script on staged copies only: ",
  extract_project
)
source(script, local = env, echo = FALSE)
message(
  "Extraction finished. Review QC outputs before building the analysis manifest."
)
