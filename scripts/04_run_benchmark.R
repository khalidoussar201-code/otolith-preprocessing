# Project authors: Omar Ben Cherif and Khalid Oussar

# Stage 4: run the four-condition preprocessing experiment and geographic classifier.
# Run from the opened .Rproj: source("scripts/04_run_benchmark.R")
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(root, "run_preprocessing_experiment.R"), local = globalenv())
