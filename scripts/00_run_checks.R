# Project authors: Omar Ben Cherif and Khalid Oussar

# Run in RStudio from the opened .Rproj:
# source("scripts/00_run_checks.R")
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "load_benchmark.R"), local = FALSE)
if (
  !requireNamespace("yaml", quietly = TRUE) ||
    !requireNamespace("nnet", quietly = TRUE)
) {
  stop("Install yaml and nnet first")
}
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
res <- run_synthetic_tests(
  cfg,
  file.path(root, cfg$output_dir, "reproducibility")
)
stopifnot(all(res$passed))
cat(sprintf(
  "PASS: %d synthetic transformation tests. No study data were read.\n",
  nrow(res)
))
# Smoke-test fold-local mixed-variable encoding and scoring.
tr <- data.frame(age = c(2, 3, NA, 4), sex = c("F", "M", "F", "F"))
te <- data.frame(age = c(5, NA), sex = c("new-level", "M"))
z <- make_biological_design(tr, te, "age", "sex")
stopifnot(
  nrow(z$train) == 4L,
  nrow(z$test) == 2L,
  all(is.finite(z$train)),
  all(is.finite(z$test))
)
sc <- fast_weighted_scores(
  c("A", "A", "B", "B"),
  c("A", "B", "B", "B"),
  c("A", "B")
)
stopifnot(isTRUE(all.equal(unname(sc["balanced_accuracy"]), .75)))
cat(
  "PASS: mixed biological-variable fold-local encoding and weighted scoring.\n"
)
