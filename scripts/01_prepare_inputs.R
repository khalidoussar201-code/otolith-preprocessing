# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 1: join selected metadata CSVs to image files and make isolated copies.
# Run from the opened .Rproj: source("scripts/01_prepare_inputs.R")
for (module in c("read_metadata", "stage_images", "prepare_inputs")) {
  source(file.path("R", "inputs", paste0(module, ".R")), local = TRUE)
}
root <- find_project_root()
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
prepare_inputs(root, cfg)
