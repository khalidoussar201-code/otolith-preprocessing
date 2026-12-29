# Project authors: Omar Ben Cherif and Khalid Oussar

# Software integration test only: artificial rows in a disposable temp directory.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "load_benchmark.R"), local = FALSE)
tmp <- tempfile("otolith-biology-stage-test-")
dir.create(tmp, recursive = TRUE)
set.seed(741)
classes <- c("North", "South", "East", "West")
meta <- do.call(
  rbind,
  lapply(seq_along(classes), function(cl) {
    n <- 6L
    data.frame(
      specimen_id = paste0("S", cl, "_", seq_len(n)),
      population = classes[cl],
      group_id = paste0("G", cl, "_", seq_len(n)),
      age_years = sample(1:6, n, replace = TRUE),
      fish_length_mm = rnorm(n, 300 + 5 * cl, 20),
      sex = rep(c("F", "M"), length.out = n),
      maturity = rep(c("1", "2"), length.out = n),
      fish_weight_g = rnorm(n, 300, 40),
      sampling_year = rep(2019:2020, length.out = n),
      stringsAsFactors = FALSE
    )
  })
)
fold <- make_fold_assignment(meta$population, meta$group_id, 3L, 781)
folds <- data.frame(
  specimen_id = meta$specimen_id,
  repetition = 1L,
  fold = fold$fold,
  group_id = meta$group_id
)
write.csv(meta, file.path(tmp, "manifest.csv"), row.names = FALSE)
dir.create(file.path(tmp, "results", "classification"), recursive = TRUE)
dir.create(file.path(tmp, "results", "descriptors"), recursive = TRUE)
dir.create(file.path(tmp, "results", "sensitivity"), recursive = TRUE)
write.csv(
  folds,
  file.path(tmp, "results", "classification", "fold_assignments.csv"),
  row.names = FALSE
)
wide <- list()
for (pipe in PIPELINES) {
  for (i in seq_len(nrow(meta))) {
    cl <- match(meta$population[i], classes)
    wide[[length(wide) + 1L]] <- data.frame(
      specimen_id = meta$specimen_id[i],
      pipeline = pipe,
      a_h01 = .5 * cl + rnorm(1, sd = .5),
      b_h01 = rnorm(1),
      c_h01 = meta$age_years[i] / 4 + rnorm(1),
      d_h01 = rnorm(1),
      check.names = FALSE
    )
  }
}
write.csv(
  do.call(rbind, wide),
  file.path(tmp, "results", "descriptors", "efd_descriptors_wide.csv"),
  row.names = FALSE
)
cfg <- list(
  input_manifest = "manifest.csv",
  output_dir = "results",
  specimen_id_col = "specimen_id",
  population_col = "population",
  group_id_col = "group_id",
  biological_numeric_predictors = c(
    "age_years",
    "fish_length_mm",
    "fish_weight_g",
    "sampling_year"
  ),
  biological_categorical_predictors = c("sex", "maturity"),
  biology_leave_one_covariate_out = TRUE,
  random_seed = 31L,
  ridge_decay = .1,
  max_iterations = 500L,
  bootstrap_replicates = 30L,
  bootstrap_seed = 41L
)
res <- run_biological_sensitivity(tmp, cfg)
stopifnot(
  nrow(res$predictions) ==
    nrow(meta) *
      length(PIPELINES) *
      (2L +
        length(cfg$biological_numeric_predictors) +
        length(cfg$biological_categorical_predictors)),
  file.exists(file.path(
    tmp,
    "results",
    "sensitivity",
    "biology_increment_group_bootstrap.csv"
  )),
  file.exists(file.path(
    tmp,
    "results",
    "sensitivity",
    "biological_covariate_ablation.csv"
  )),
  file.exists(file.path(
    tmp,
    "results",
    "sensitivity",
    "specimen_level_classification_change.csv"
  )),
  file.exists(file.path(
    tmp,
    "results",
    "sensitivity",
    "independent_group_classification_change.csv"
  ))
)
reports <- list.files(file.path(tmp, "results"), pattern = "[.]md$",
                      recursive = TRUE, full.names = TRUE)
stopifnot(length(reports) >= 1L)
for (report in reports) {
  stopifnot(software_credit %in% readLines(report, encoding = "UTF-8"))
}
unlink(tmp, recursive = TRUE)
cat(
  "PASS: synthetic biological sensitivity integration; matched grouped folds, EFD-only/full/ablation models and paired specimen/group changes. No study data used.\n"
)
