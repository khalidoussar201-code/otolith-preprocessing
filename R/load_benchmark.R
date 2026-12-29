# Project authors: Omar Ben Cherif and Khalid Oussar

# Core functions for the reproducible otolith preprocessing experiment.
# Resolve relative to this file even when a script is sourced outside the project.
.pipeline_dir <- local({
  files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  dirname(normalizePath(
    tail(files[basename(files) == "load_benchmark.R"], 1L),
    mustWork = TRUE
  ))
})
for (.module in c(
  "support/files",
  "support/parallel",
  "support/run_metadata",
  "inputs/manifest",
  "contours/read_coordinates",
  "contours/preprocess",
  "contours/geometry",
  "contours/fourier_descriptors",
  "contours/build_features",
  "validation/grouped_folds",
  "validation/metrics",
  "validation/multinomial_model",
  "validation/compare_conditions",
  "validation/cross_validation",
  "validation/synthetic_checks",
  "biology/encode_covariates",
  "biology/compare_models",
  "biology/run_analysis",
  "smoothing/build_features",
  "smoothing/compare_iterations",
  "smoothing/run_analysis",
  "reports/write_outputs",
  "reports/figures",
  "reports/scientific_report",
  "run_benchmark"
)) {
  source(file.path(.pipeline_dir, paste0(.module, ".R")), local = TRUE)
}
rm(.module, .pipeline_dir)
