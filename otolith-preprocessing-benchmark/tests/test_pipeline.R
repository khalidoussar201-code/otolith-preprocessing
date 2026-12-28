# Run through the exact project entry point with: Rscript run_preprocessing_experiment.R --self-test
# This test file is also usable from Rscript tests/test_pipeline.R.
args <- commandArgs(trailingOnly = FALSE)
f <- grep("^--file=", args, value = TRUE)
if (!length(f)) stop("Run via Rscript tests/test_pipeline.R from the project directory")
test_path <- normalizePath(sub("^--file=", "", f[1L]), mustWork = TRUE)
root <- dirname(dirname(test_path))
source(file.path(root, "R", "otolith_pipeline.R"))
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
res <- run_synthetic_tests(cfg, file.path(root, "results", "reproducibility"))
stopifnot(all(res$passed))
cat(sprintf("PASS: %d synthetic geometry/EFD tests\n", nrow(res)))
