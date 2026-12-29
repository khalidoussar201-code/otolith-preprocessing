# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 3: connect reviewed metadata rows to extracted raw contour CSVs.
# First edit working/manifest_review.csv and fill group_id from verified sampling IDs.
# Run from the opened .Rproj: source("scripts/03_build_analysis_manifest.R")
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
source(file.path(root, "R", "inputs", "build_manifest.R"), local = TRUE)
build_manifest(root, cfg)
