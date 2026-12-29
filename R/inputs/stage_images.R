# Project authors: Omar Ben Cherif and Khalid Oussar

# Work on copies. Keep the original image path for later review.
stage_images <- function(meta, root, cfg) {
  staging_root <- file.path(root, cfg$extraction_project_dir)
  resources_root <- file.path(staging_root, "Resources")
  if (
    dir.exists(resources_root) &&
      length(list.files(
        resources_root,
        all.files = TRUE,
        no.. = TRUE,
        recursive = TRUE
      ))
  ) {
    stop(
      "Staged Resources already exists and is not empty. Archive/remove only the generated folder manually before restaging: ",
      resources_root
    )
  }
  dir.create(resources_root, recursive = TRUE, showWarnings = FALSE)
  matched <- which(meta$image_match)
  if (!length(matched)) {
    stop(
      "None of the metadata image IDs matched the image filenames. See the project README; do not rename originals yet."
    )
  }
  meta$staged_image_path <- rep("", nrow(meta))
  meta$staged_population_folder <- rep("", nrow(meta))
  for (i in matched) {
    folder <- slug_label(meta$population[i])
    target_dir <- file.path(resources_root, folder)
    dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
    src <- meta$image_path_original[i]
    dest <- file.path(target_dir, basename(src))
    if (
      !file.copy(
        src,
        dest,
        overwrite = FALSE,
        copy.mode = FALSE,
        copy.date = TRUE
      )
    ) {
      stop("Could not make a safe staged copy of: ", src)
    }
    meta$staged_image_path[i] <- file.path(
      cfg$extraction_project_dir,
      "Resources",
      folder,
      basename(src)
    )
    meta$staged_population_folder[i] <- folder
  }
  meta$staged_image_path[is.na(meta$staged_image_path)] <- ""
  meta$staged_population_folder[is.na(meta$staged_population_folder)] <- ""

  meta
}
