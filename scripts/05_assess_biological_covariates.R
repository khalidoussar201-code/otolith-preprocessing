# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 5: compare geographic classification with EFDs alone vs EFDs plus biology.
# Run after the primary preprocessing/classification analysis:
# source("scripts/05_assess_biological_covariates.R")
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "load_benchmark.R"), local = FALSE)
if (
  !requireNamespace("yaml", quietly = TRUE) ||
    !requireNamespace("nnet", quietly = TRUE)
) {
  stop("Install yaml and nnet first")
}
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
parallel_info <- setup_parallel_backend(cfg, "biological sensitivity")
write_parallel_run_info(
  file.path(
    root,
    cfg$output_dir,
    "reproducibility",
    "parallel_biology_run_info.csv"
  ),
  cfg,
  parallel_info
)
tryCatch(
  run_biological_sensitivity(root, cfg),
  finally = reset_parallel_backend()
)
