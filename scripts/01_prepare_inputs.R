# Stage 1: join selected metadata CSVs to image files and make isolated copies.
# Run from the opened .Rproj: source("scripts/01_prepare_inputs.R")
source(file.path("R", "input_helpers.R"))
root <- find_project_root()
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
metadata_dir <- file.path(root, cfg$zone_metadata_dir)
image_dir <- file.path(root, cfg$original_image_dir)
active_only <- isTRUE(cfg$prepare_active_combination_only)
if (active_only) {
  active_dir <- file.path(root, cfg$active_combination_dir)
  metadata_files <- list.files(active_dir, pattern = "\\.csv$", full.names = TRUE, ignore.case = TRUE)
  metadata_files <- metadata_files[!grepl("excluded|counts|summary|manifest", basename(metadata_files), ignore.case = TRUE)]
  if (!length(metadata_files)) stop("No active final-combination zone CSV files found in: ", active_dir)
  expected_zones <- length(metadata_files)
  message("Active-combination-only mode: staging metadata from ", active_dir)
} else {
  metadata_files <- list.files(metadata_dir, pattern = "\\.csv$", full.names = TRUE, ignore.case = TRUE)
  if (!length(metadata_files)) stop("Put the geographic-zone CSV files in: ", metadata_dir)
  expected_zones <- as.integer(cfg$expected_zone_count)
}
if (!dir.exists(image_dir)) stop("Create/copy your original image folder at: ", image_dir)
image_paths <- list.files(image_dir, pattern = "\\.(jpg|jpeg|png|tif|tiff)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
if (!length(image_paths)) stop("No supported image files found under: ", image_dir)

meta_list <- lapply(metadata_files, function(f) {
  d <- read_metadata_table(f, cfg$metadata_delimiter, cfg$metadata_decimal_mark,
    c(cfg$image_id_source_col, cfg$fish_reference_source_col, cfg$population_source_col))
  need <- c(cfg$image_id_source_col, cfg$population_source_col)
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("Missing required column(s) in ", basename(f), ": ", paste(miss, collapse = ", "))
  d$metadata_source_file <- basename(f)
  d
})
all_names <- unique(unlist(lapply(meta_list, names), use.names = FALSE))
for (i in seq_along(meta_list)) for (nm in setdiff(all_names, names(meta_list[[i]]))) meta_list[[i]][[nm]] <- NA
meta <- do.call(rbind, lapply(meta_list, function(d) d[, all_names, drop = FALSE]))
meta$specimen_id <- clean_image_id(meta[[cfg$image_id_source_col]])
meta$population <- trimws(as.character(meta[[cfg$population_source_col]]))
unknown <- !is.na(meta$population) & grepl(cfg$exclude_population_regex, meta$population, ignore.case = TRUE, perl = TRUE)
excluded_unknown <- meta[unknown, , drop = FALSE]
meta <- meta[!unknown, , drop = FALSE]
invalid <- is.na(meta$specimen_id) | !nzchar(meta$specimen_id) | is.na(meta$population) | !nzchar(meta$population)
invalid_metadata <- meta[invalid, , drop = FALSE]
meta <- meta[!invalid, , drop = FALSE]
zones <- sort(unique(meta$population))
if (length(zones) != expected_zones) {
  stop(sprintf("Expected %d known zones after excluding '%s', found %d: %s.",
    expected_zones, cfg$exclude_population_regex, length(zones), paste(zones, collapse = " | ")))
}
meta$key <- tolower(meta$specimen_id)
if (anyDuplicated(meta$key)) {
  dup <- unique(meta$specimen_id[duplicated(meta$key) | duplicated(meta$key, fromLast = TRUE)])
  stop("Duplicate image IDs across included rows or zones: ", paste(head(dup, 20), collapse = ", "), ". Resolve duplicates rather than silently dropping specimens.")
}

image_index <- data.frame(image_path = normalizePath(image_paths, winslash = "/", mustWork = TRUE),
  image_id = clean_image_id(tools::file_path_sans_ext(basename(image_paths))), stringsAsFactors = FALSE)
image_index$key <- tolower(image_index$image_id)
if (anyDuplicated(image_index$key)) {
  dup <- unique(image_index$key[duplicated(image_index$key) | duplicated(image_index$key, fromLast = TRUE)])
  stop("Multiple original images share an image-ID stem; disambiguate before staging: ", paste(head(dup, 20), collapse = ", "))
}
idx <- match(meta$key, image_index$key)
meta$image_match <- !is.na(idx)
meta$image_path_original <- ifelse(meta$image_match, image_index$image_path[idx], NA_character_)

# Canonical biology fields used later by the optional biological-sensitivity stage.
get_source_field <- function(source, numeric = FALSE) {
  if (!source %in% names(meta)) return(rep(NA, nrow(meta)))
  if (numeric) parse_numeric_field(meta[[source]]) else trimws(as.character(meta[[source]]))
}
meta$age_years <- get_source_field(cfg$bio_age_source_col, TRUE)
meta$fish_length_mm <- get_source_field(cfg$bio_length_source_col, TRUE)
meta$fish_weight_g <- get_source_field(cfg$bio_weight_source_col, TRUE)
meta$sex <- get_source_field(cfg$bio_sex_source_col)
meta$maturity <- get_source_field(cfg$bio_maturity_source_col)
meta$sampling_year <- get_source_field(cfg$bio_year_source_col, TRUE)
meta$fish_reference_candidate <- get_source_field(cfg$fish_reference_source_col)
meta$group_id <- "" # Require explicit confirmation, retaining the original candidate.

staging_root <- file.path(root, cfg$extraction_project_dir)
resources_root <- file.path(staging_root, "Resources")
if (dir.exists(resources_root) && length(list.files(resources_root, all.files = TRUE, no.. = TRUE, recursive = TRUE))) {
  stop("Staged Resources already exists and is not empty. Archive/remove only the generated folder manually before restaging: ", resources_root)
}
dir.create(resources_root, recursive = TRUE, showWarnings = FALSE)
matched <- which(meta$image_match)
if (!length(matched)) stop("None of the metadata image IDs matched the image filenames. See the project README; do not rename originals yet.")
meta$staged_image_path <- rep("", nrow(meta))
meta$staged_population_folder <- rep("", nrow(meta))
for (i in matched) {
  folder <- slug_label(meta$population[i])
  target_dir <- file.path(resources_root, folder)
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  src <- meta$image_path_original[i]
  dest <- file.path(target_dir, basename(src))
  if (!file.copy(src, dest, overwrite = FALSE, copy.mode = FALSE, copy.date = TRUE)) stop("Could not make a safe staged copy of: ", src)
  meta$staged_image_path[i] <- file.path(cfg$extraction_project_dir, "Resources", folder, basename(src))
  meta$staged_population_folder[i] <- folder
}
meta$staged_image_path[is.na(meta$staged_image_path)] <- ""
meta$staged_population_folder[is.na(meta$staged_population_folder)] <- ""

# Use metadata as the full review template. Fill group_id manually from a verified
# fish/tow linkage before Stage 3; this script deliberately does not guess it.
review <- meta[meta$image_match, , drop = FALSE]
review$contour_path <- "" # Stage 3 fills this from raw_contours after extraction.
review_file <- file.path(root, cfg$manifest_review_path)
dir.create(dirname(review_file), recursive = TRUE, showWarnings = FALSE)
write.csv(review, review_file, row.names = FALSE, na = "", fileEncoding = "UTF-8")
write.csv(meta, file.path(root, "working", "combined_zone_metadata.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
dir.create(file.path(root, "results", "data_quality"), recursive = TRUE, showWarnings = FALSE)
if (nrow(invalid_metadata)) write.csv(invalid_metadata, file.path(root, "results", "data_quality", "invalid_metadata_rows.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
linkage <- meta[, intersect(c("specimen_id", "population", "metadata_source_file", "image_path_original", "image_match", "group_id", "fish_reference_candidate"), names(meta)), drop = FALSE]
linkage$match_reason <- ifelse(linkage$image_match, "matched by case-insensitive filename stem", "no exact case-insensitive filename-stem match")
write.csv(linkage, file.path(root, cfg$linkage_report_path), row.names = FALSE, na = "", fileEncoding = "UTF-8")
if (nrow(excluded_unknown)) write.csv(excluded_unknown, file.path(root, "results", "data_quality", "excluded_unknown_zone_metadata.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
cat(sprintf("Prepared %d matched image copies from %d selected metadata rows across %d zones.\n", nrow(review), nrow(meta), length(zones)))
cat("Original images were not changed. Review:", review_file, "\n")
cat("NEXT: inspect the ID matches and fill group_id using the true fish or sampling-haul linkage before continuing.\n")
if (any(!meta$image_match)) warning(sum(!meta$image_match), " metadata row(s) did not match an image filename; see ", cfg$linkage_report_path)
