# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 2 supplies project_path in a private environment. Keep the extractor's
# geometry functions separate from those used by the benchmark.
modules <- c(
  "setup.R",
  "settings.R",
  "utilities.R",
  "thresholding.R",
  "component_screening.R",
  "contour_diagnostics.R",
  "mask_repair.R",
  "contour_smoothing.R",
  "watershed.R",
  "normalization.R",
  "exports.R",
  "process_image.R",
  "run_batch.R"
)
for (module in modules) {
  source(file.path("R", "extraction", module), local = TRUE)
}
