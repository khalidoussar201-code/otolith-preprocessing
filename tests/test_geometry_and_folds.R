# Project authors: Omar Ben Cherif and Khalid Oussar

# Run through the exact project entry point with: Rscript run_preprocessing_experiment.R --self-test
# This test file is also usable from Rscript tests/test_geometry_and_folds.R.
args <- commandArgs(trailingOnly = FALSE)
f <- grep("^--file=", args, value = TRUE)
if (!length(f)) {
  stop(
    "Run via Rscript tests/test_geometry_and_folds.R from the project directory"
  )
}
test_path <- normalizePath(sub("^--file=", "", f[1L]), mustWork = TRUE)
root <- dirname(dirname(test_path))
source(file.path(root, "R", "load_benchmark.R"))
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
res <- run_synthetic_tests(cfg, file.path(root, "results", "reproducibility"))
stopifnot(all(res$passed))
cat(sprintf("PASS: %d synthetic geometry/EFD tests\n", nrow(res)))

# With equal, single-class groups each fold should receive the same class counts.
pop <- rep(c("A", "B"), each = 20L)
for (seed in 1:20) {
  assignment <- make_fold_assignment(pop, seq_along(pop), 5L, seed)
  stopifnot(all(table(pop, assignment$fold) == 4L))
}
cat("PASS: grouped splits balance equal-size classes across five folds.\n")
