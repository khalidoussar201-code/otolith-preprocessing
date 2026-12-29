# Project authors: Omar Ben Cherif and Khalid Oussar

# End-to-end software integration test. All generated specimens are synthetic and
# kept in tempdir(); no synthetic outputs are written to the study-results folder.
args <- commandArgs(trailingOnly = FALSE)
f <- grep("^--file=", args, value = TRUE)
if (!length(f)) {
  stop("Run with Rscript tests/test_end_to_end.R from the project folder")
}
script_path <- normalizePath(sub("^--file=", "", f[1L]), mustWork = TRUE)
root <- dirname(dirname(script_path))
options(error = function() {
  traceback(20L)
  q(status = 1L)
})
source(file.path(root, "R", "load_benchmark.R"))
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
tmp <- tempfile("otolith-synthetic-integration-")
dir.create(tmp, recursive = TRUE)
dir.create(file.path(tmp, "input", "contours"), recursive = TRUE)
set.seed(501)
labels <- c("A", "B", "C")
rows <- list()
for (cl in seq_along(labels)) {
  for (i in seq_len(10L)) {
    n <- 360L
    theta <- seq(0, 2 * pi, length.out = n + 1L)[-(n + 1L)]
    rr <- switch(
      cl,
      1L,
      1 + .08 * cos(3 * theta) + .025 * sin(6 * theta),
      2L,
      1 + .10 * cos(4 * theta + .2) + .02 * sin(7 * theta),
      3L,
      1 + .11 * sin(5 * theta) + .02 * cos(8 * theta)
    )
    xy <- cbind(
      (1.7 + runif(1, -.1, .1)) * rr * cos(theta),
      (1.1 + runif(1, -.1, .1)) * rr * sin(theta)
    )
    ang <- runif(1, -pi, pi)
    rot <- matrix(c(cos(ang), -sin(ang), sin(ang), cos(ang)), 2L, byrow = TRUE)
    xy <- sweep(xy %*% rot, 2L, c(runif(1, -10, 10), runif(1, -5, 5)), "+")
    shift <- sample.int(n, 1L) - 1L
    ix <- c(seq.int(shift + 1L, n), if (shift) seq_len(shift) else integer())
    xy <- xy[ix, , drop = FALSE]
    id <- sprintf("%03d", (cl - 1L) * 10L + i)
    path <- file.path(tmp, "input", "contours", paste0(id, ".csv"))
    utils::write.csv(
      data.frame(x = xy[, 1], y = xy[, 2]),
      path,
      row.names = FALSE
    )
    rows[[length(rows) + 1L]] <- data.frame(
      specimen_id = id,
      population = labels[cl],
      group_id = sprintf("%04d", (cl - 1L) * 5L + ceiling(i / 2)),
      pixel_size_x = .2,
      pixel_size_y = .3,
      calibration_unit = if (i == 1L) "cm" else "mm",
      contour_path = file.path("input", "contours", paste0(id, ".csv")),
      stringsAsFactors = FALSE
    )
  }
}
utils::write.csv(
  do.call(rbind, rows),
  file.path(tmp, "input", "manifest.csv"),
  row.names = FALSE
)
cfg$input_manifest <- "input/manifest.csv"
cfg$output_dir <- "test_results"
cfg$point_count <- 128L
cfg$harmonics <- 10L
cfg$requested_folds <- 3L
cfg$repetitions <- 2L
cfg$bootstrap_replicates <- 30L
cfg$max_iterations <- 500L
cfg$write_contour_overlay_pdf <- TRUE
res <- run_experiment(cfg, tmp)
stopifnot(nrow(res$results$qc) == 30L * 4L)
stopifnot(nrow(res$results$efd_wide) == 30L * 4L)
stopifnot(nrow(res$classification$predictions) == 30L * 4L * 2L)
stopifnot(all(
  res$results$qc$normalized_scale_check[
    !is.na(res$results$qc$normalized_scale_check)
  ] <
    1e-9
))
need <- c(
  "results/quality_control/contour_quality_control.csv",
  "results/descriptors/efd_descriptors_long.csv",
  "results/classification/fold_assignments.csv",
  "results/classification/out_of_fold_predictions.csv",
  "results/classification/paired_pipeline_comparisons.csv",
  "results/quality_control/contour_overlay_examples.pdf",
  "test_results/scientific_report.md"
)
# Actual output_dir for this test is test_results; replace the normal result paths.
need <- file.path(tmp, sub("^results/", "test_results/", need))
stopifnot(all(file.exists(need)))
stopifnot(length(unique(res$classification$folds$specimen_id)) == 30L)
stopifnot(
  identical(res$manifest$specimen_id, sprintf("%03d", 1:30)),
  identical(res$manifest$group_id, rep(sprintf("%04d", 1:15), each = 2)),
  !manifest_calibration(res$manifest, cfg)$enabled
)
cal <- res$manifest
cal$calibration_unit <- "mm"
stopifnot(manifest_calibration(cal, cfg)$enabled)
cal$pixel_size_y[2] <- NA
stopifnot(!manifest_calibration(cal, cfg)$enabled)
for (fr in split(
  res$classification$folds,
  res$classification$folds$repetition
)) {
  stopifnot(all(vapply(
    split(fr$fold, fr$group_id),
    function(x) length(unique(x)) == 1L,
    logical(1)
  )))
}
if (requireNamespace("future.apply", quietly = TRUE)) {
  cfg$parallel_workers <- 2L
  info <- setup_parallel_backend(cfg, "integration test")
  parallel_result <- tryCatch(
    run_classification(res$manifest, res$results$efd_wide, cfg, NULL),
    finally = reset_parallel_backend()
  )
  stopifnot(identical(res$classification, parallel_result))
}
# Run the smoothing script in a new R session with the same synthetic inputs.
cfg$smoothing_sensitivity_iterations <- c(0L, 2L)
dir.create(file.path(tmp, "config"))
yaml::write_yaml(cfg, file.path(tmp, "config/analysis_config.yml"))
stopifnot(all(file.copy(
  file.path(root, c("R", "scripts", "run_preprocessing_experiment.R")),
  tmp,
  recursive = TRUE
)))
local({
  old <- setwd(tmp)
  on.exit(setwd(old))
  stopifnot(
    system2(
      file.path(R.home("bin"), "Rscript"),
      "scripts/06_assess_smoothing.R"
    ) ==
      0L
  )
  qc <- read.csv("test_results/smoothing_sensitivity/smoothing_geometry_qc.csv")
  stopifnot(nrow(qc) == 60L, all(!qc$calibrated_coordinates))

  # Exercise the default two-class workflow through the actual CLI and confirm
  # that another invocation cannot overwrite a completed experiment.
  binary <- subset(cal, population != "C")
  binary$pixel_size_y <- .3
  write.csv(binary, "input/manifest.csv", row.names = FALSE)
  cfg$output_dir <- "results/binary"
  cfg$parallel_workers <- 1L
  yaml::write_yaml(cfg, "config/analysis_config.yml")
  run <- function() {
    system2(
      file.path(R.home("bin"), "Rscript"),
      "scripts/04_run_benchmark.R",
      stdout = TRUE,
      stderr = TRUE
    )
  }
  first <- run()
  if (!is.null(attr(first, "status"))) {
    stop(paste(first, collapse = "\n"))
  }
  pred <- read.csv("results/binary/classification/out_of_fold_predictions.csv")
  stopifnot(nrow(pred) == 160L, all(abs(pred$prob_A + pred$prob_B - 1) < 1e-10))
  second <- suppressWarnings(run())
  stopifnot(
    attr(second, "status") != 0L,
    any(grepl("already contains a completed experiment", second))
  )
})
reports <- list.files(file.path(tmp, "test_results"), pattern = "[.]md$",
                      recursive = TRUE, full.names = TRUE)
stopifnot(length(reports) >= 5L)
for (report in reports) {
  stopifnot(software_credit %in% readLines(report, encoding = "UTF-8"))
}
unlink(tmp, recursive = TRUE)
cat(
  "PASS: synthetic end-to-end pipeline created all four conditions, descriptors, grouped folds, predictions, paired comparisons, and report; temporary fixture removed on exit.\n"
)
