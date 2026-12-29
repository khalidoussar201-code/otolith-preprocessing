# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# Batch driver and calibration export
# -----------------------------------------------------------------------------
write_config_export <- function(path, cfg) {
  values <- vapply(cfg, function(z) paste(z, collapse = ";"), character(1))
  write.csv(data.frame(parameter = names(values), value = unname(values), stringsAsFactors = FALSE), path, row.names = FALSE)
}

if (!dir.exists(resources_folder)) stop("Resources folder not found: ", resources_folder)
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
batch_metadata_folder <- file.path(output_folder, "_batch_metadata")
dir.create(batch_metadata_folder, recursive = TRUE, showWarnings = FALSE)
write_config_export(file.path(batch_metadata_folder, "effective_configuration.csv"), CONFIG)

population_folders <- list.dirs(resources_folder, recursive = FALSE, full.names = TRUE)
if (!length(population_folders)) stop("No population subfolders found in Resources/.")

# Parallel input list: all supported image files in every immediate population
# subfolder of Resources/. Each image is independent and writes only files named
# from its own image ID, so no two workers write the same output file.
detected_cores <- parallel::detectCores(logical = TRUE)
if (is.na(detected_cores) || detected_cores < 1L) detected_cores <- 1L
reserve_cores <- suppressWarnings(as.integer(Sys.getenv("OTOLITH_RESERVE_LOGICAL_CORES", "0")))
if (is.na(reserve_cores) || reserve_cores < 0L) reserve_cores <- 0L
max_safe_workers <- max(1L, as.integer(detected_cores) - reserve_cores)
requested_workers <- as.integer(CONFIG$workers)
if (is.na(requested_workers) || requested_workers < 1L) requested_workers <- 1L
worker_count <- min(requested_workers, max_safe_workers)

# multisession is deliberately used instead of multicore/mclapply: it is safe in
# RStudio and works on Windows, Linux, and macOS. Each worker is an independent
# R process, so choose worker_count according to available RAM.
future::plan(future::multisession, workers = worker_count)

batch_start <- Sys.time()
all_qc <- list()
for (population_folder in population_folders) {
  population <- basename(population_folder)
  images <- list.files(population_folder, pattern = CONFIG$extensions, ignore.case = TRUE, full.names = TRUE)
  if (!length(images)) next
  pop_output_folder <- file.path(output_folder, population)
  dir.create(pop_output_folder, recursive = TRUE, showWarnings = FALSE)

  # Independent image jobs: the same process_one() algorithm is used as v3.
  # Scheduling creates multiple chunks per worker to balance slow local-fallback
  # images without making one R process per image unnecessarily.
  worker <- function(path) process_one(path, population, pop_output_folder, CONFIG)
  result <- future.apply::future_lapply(
    images,
    worker,
    future.packages = "EBImage",
    future.seed = TRUE,
    future.scheduling = CONFIG$future_scheduling
  )
  all_qc[[population]] <- rbind_fill(result)
}
future::plan(future::sequential)

batch_qc <- rbind_fill(all_qc)
if (nrow(batch_qc)) {
  write.csv(batch_qc, file.path(batch_metadata_folder, "batch_extraction_diagnostics.csv"), row.names = FALSE)

  # This is intentionally one row per image rather than per contour point. Add
  # manual labels after review, then use it to tune thresholds/weights without
  # relabelling the raw images.
  calibration <- batch_qc
  calibration$manual_status <- ""            # accepted | review | rejected
  calibration$manual_defect_class <- ""      # e.g. inward_boundary, debris, merge
  calibration$manual_boundary_score <- NA_real_ # 0-1 agreement with visible margin
  calibration$manual_notes <- ""
  write.csv(calibration, file.path(batch_metadata_folder, "calibration_template.csv"), row.names = FALSE)
}

run_manifest <- data.frame(
  pipeline_version = CONFIG$pipeline_version,
  started_at = format(batch_start, tz = "UTC", usetz = TRUE),
  finished_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  images_processed = if (nrow(batch_qc)) nrow(batch_qc) else 0L,
  accepted = if (nrow(batch_qc)) sum(batch_qc$status == "accepted", na.rm = TRUE) else 0L,
  review = if (nrow(batch_qc)) sum(batch_qc$status == "review", na.rm = TRUE) else 0L,
  rejected = if (nrow(batch_qc)) sum(batch_qc$status == "rejected", na.rm = TRUE) else 0L,
  mean_seconds_per_image = if (nrow(batch_qc) && "total_seconds" %in% names(batch_qc)) mean(batch_qc$total_seconds, na.rm = TRUE) else NA_real_,
  EBImage_version = as.character(utils::packageVersion("EBImage")),
  parallel_backend = "future::multisession",
  detected_logical_cores = detected_cores,
  workers_requested = requested_workers,
  workers_used = worker_count,
  future_scheduling = CONFIG$future_scheduling,
  Momocs_available = requireNamespace("Momocs", quietly = TRUE),
  stringsAsFactors = FALSE
)
write.csv(run_manifest, file.path(batch_metadata_folder, "run_manifest.csv"), row.names = FALSE)

message("Finished. Review _batch_metadata/batch_extraction_diagnostics.csv, _batch_metadata/calibration_template.csv, and per-image PNG previews before morphometric analysis.")

# References incorporated into the method report:
# SEANOE dataset: https://www.seanoe.org/data/00798/91023/
# EBImage: https://bioc.r-universe.dev/EBImage
# EBImage adaptive threshold: https://rdrr.io/bioc/EBImage/man/thresh.html
# EBImage connected components: https://rdrr.io/bioc/EBImage/man/bwlabel.html
# EBImage contours: https://rdrr.io/bioc/EBImage/man/ocontour.html
# Momocs Fourier descriptor documentation: https://momx.github.io/Momocs/reference/efourier.html
