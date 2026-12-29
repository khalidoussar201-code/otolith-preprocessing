#!/usr/bin/env Rscript
# Project authors: Omar Ben Cherif and Khalid Oussar

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (
  length(file_arg) &&
    basename(sub("^--file=", "", file_arg[1L])) ==
      "run_preprocessing_experiment.R"
) {
  script_path <- normalizePath(
    sub("^--file=", "", file_arg[1L]),
    mustWork = TRUE
  )
  project_root <- dirname(script_path)
} else {
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  candidates <- unique(c(
    getwd(),
    if (!is.null(ofile)) dirname(normalizePath(ofile, mustWork = TRUE))
  ))
  project_root <- NULL
  for (candidate in candidates) {
    p <- normalizePath(candidate, winslash = "/", mustWork = TRUE)
    repeat {
      if (file.exists(file.path(p, "config", "analysis_config.yml"))) {
        project_root <- p
        break
      }
      parent <- dirname(p)
      if (identical(parent, p)) {
        break
      }
      p <- parent
    }
    if (!is.null(project_root)) break
  }
  if (is.null(project_root)) {
    stop(
      "Cannot find the project root (config/analysis_config.yml). Open the .Rproj file or run Rscript from the project folder."
    )
  }
}
source(file.path(project_root, "R", "load_benchmark.R"), local = FALSE)
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop(
    "Required package 'yaml' is missing. Install it with install.packages('yaml')."
  )
}
if (!requireNamespace("nnet", quietly = TRUE)) {
  stop(
    "Required package 'nnet' is missing. Install it with install.packages('nnet')."
  )
}
config_path <- file.path(project_root, "config", "analysis_config.yml")
if (!file.exists(config_path)) {
  stop("Configuration not found: ", config_path)
}
cfg <- yaml::read_yaml(config_path)
cfg$input_manifest <- cfg$active_analysis_manifest %||% cfg$input_manifest
required_config <- c(
  "input_manifest",
  "output_dir",
  "specimen_id_col",
  "population_col",
  "group_id_col",
  "contour_path_col",
  "point_count",
  "harmonics",
  "smoothing_radius",
  "smoothing_passes",
  "requested_folds",
  "repetitions",
  "random_seed",
  "ridge_decay",
  "max_iterations",
  "bootstrap_replicates",
  "bootstrap_seed"
)
missing_cfg <- setdiff(required_config, names(cfg))
if (length(missing_cfg)) {
  stop("Configuration is missing: ", paste(missing_cfg, collapse = ", "))
}
if (as.integer(cfg$point_count) < 20L) {
  stop("point_count must be at least 20")
}
if (
  as.integer(cfg$harmonics) < 1L ||
    as.integer(cfg$harmonics) > floor((as.integer(cfg$point_count) - 1L) / 2L)
) {
  stop(
    "harmonics must be positive and no greater than floor((point_count-1)/2)"
  )
}
if (as.integer(cfg$repetitions) < 1L || as.integer(cfg$requested_folds) < 2L) {
  stop("At least one repetition and two requested folds are required")
}
if (as.numeric(cfg$ridge_decay) < 0 || as.integer(cfg$max_iterations) < 1L) {
  stop("Invalid classifier regularization/iteration settings")
}
self_test <- "--self-test" %in% commandArgs(trailingOnly = TRUE)
repro_dir <- file.path(project_root, cfg$output_dir, "reproducibility")
if (self_test) {
  repro_dir <- file.path(repro_dir, "self_test")
} else if (
  file.exists(file.path(project_root, cfg$output_dir, "scientific_report.md"))
) {
  stop(
    "This output_dir already contains a completed experiment. Set output_dir to a new run directory in config/analysis_config.yml."
  )
}
parallel_info <- if (!self_test) setup_parallel_backend(cfg, "main experiment")
ensure_dir(repro_dir)
start <- Sys.time()
log <- c(
  paste("Started", format(start, tz = "UTC", usetz = TRUE)),
  paste("Project root:", project_root),
  paste("Config:", config_path)
)
if (self_test) {
  test <- run_synthetic_tests(cfg, repro_dir)
  write_runtime_info(
    repro_dir,
    cfg,
    c(
      log,
      "Mode: synthetic software checks only",
      paste("Tests passed:", sum(test$passed)),
      paste("Tests failed:", sum(!test$passed)),
      "No study data were read."
    )
  )
  message(
    "Synthetic tests passed: ",
    sum(test$passed),
    "/",
    nrow(test),
    ". No study-data analysis was run."
  )
} else {
  tryCatch(
    {
      run_experiment(cfg, project_root, parallel_info)
      finish <- Sys.time()
      write_runtime_info(
        repro_dir,
        cfg,
        c(
          log,
          "Mode: real study-data run",
          paste("Finished", format(finish, tz = "UTC", usetz = TRUE)),
          paste(
            "Elapsed seconds:",
            round(as.numeric(difftime(finish, start, units = "secs")), 3)
          ),
          "Status: completed"
        )
      )
      message(
        "Completed. See ",
        file.path(cfg$output_dir, "scientific_report.md")
      )
    },
    error = function(e) {
      msg <- paste("Stopped:", conditionMessage(e))
      write_runtime_info(
        repro_dir,
        cfg,
        c(
          log,
          msg,
          paste("Stopped", format(Sys.time(), tz = "UTC", usetz = TRUE))
        )
      )
      reset_parallel_backend()
      stop(msg, call. = FALSE)
    }
  )
}
if (!self_test) {
  reset_parallel_backend()
}
