# Project authors: Omar Ben Cherif and Khalid Oussar

# Join reviewed specimen IDs to the exact filenames written by Stage 2.
build_manifest <- function(root, cfg) {
  review_path <- file.path(root, cfg$manifest_review_path)
  if (!file.exists(review_path)) {
    stop("Review manifest not found. Run Stage 1 first: ", review_path)
  }
  review <- utils::read.csv(
    review_path,
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA")
  )
  need <- c(
    "specimen_id",
    "population",
    "group_id",
    "staged_population_folder",
    "staged_image_path"
  )
  missing <- setdiff(need, names(review))
  if (length(missing)) {
    stop("Review manifest missing: ", paste(missing, collapse = ", "))
  }
  review$group_id <- trimws(review$group_id)
  if (
    anyNA(review$group_id) ||
      any(!nzchar(trimws(as.character(review$group_id))))
  ) {
    stop(
      "Fill group_id for every row in working/manifest_review.csv. Choose verified fish IDs if multiple otoliths/images per fish must stay together; choose a haul/tow group if evaluating transfer to new hauls. Do not use row numbers."
    )
  }
  if (anyDuplicated(tolower(review$specimen_id))) {
    stop("specimen_id must be unique in the review manifest")
  }
  # The extractor names CSVs from the staged filename, including its exact case.
  stem <- tools::file_path_sans_ext(basename(review$staged_image_path))
  if (anyNA(stem) || any(!nzchar(stem))) {
    stop("Missing staged image filename")
  }
  contour_path <- file.path(
    cfg$extraction_project_dir,
    "Results",
    "Contours",
    review$staged_population_folder,
    "csv",
    "raw_contours",
    paste0(stem, ".csv")
  )
  exists <- file.exists(file.path(root, contour_path))
  linkage <- data.frame(
    specimen_id = review$specimen_id,
    population = review$population,
    group_id = review$group_id,
    contour_path = contour_path,
    contour_exists = exists,
    stringsAsFactors = FALSE
  )
  write.csv(
    linkage,
    file.path(root, cfg$contour_linkage_report_path),
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
  if (!any(exists)) {
    raw_dir <- file.path(
      root,
      cfg$extraction_project_dir,
      "Results",
      "Contours"
    )
    raw_files <- if (dir.exists(raw_dir)) {
      list.files(
        raw_dir,
        pattern = "\\.csv$",
        recursive = TRUE,
        full.names = TRUE
      )
    } else {
      character()
    }
    run_manifest <- file.path(raw_dir, "_batch_metadata", "run_manifest.csv")
    hint <- if (!dir.exists(raw_dir)) {
      "the contour output directory does not exist; run scripts/02_extract_contours.R"
    } else if (!length(raw_files)) {
      "the contour output directory exists but contains no CSV files; inspect the extraction console and _batch_metadata"
    } else {
      paste0(
        "CSV outputs exist, but none match the expected zone/stem paths; inspect ",
        cfg$contour_linkage_report_path
      )
    }
    if (file.exists(run_manifest)) {
      rm <- tryCatch(
        utils::read.csv(run_manifest, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (!is.null(rm) && nrow(rm)) {
        hint <- paste0(
          hint,
          "; extraction run manifest reports ",
          nrow(rm),
          " image record(s)"
        )
      }
    }
    stop(
      "No manifest contour paths exist. ",
      hint,
      ". Expected first path: ",
      contour_path[1L]
    )
  }
  manifest <- review[exists, , drop = FALSE]
  manifest$contour_path <- contour_path[exists]
  # Keep canonical fields and source columns; manifest includes the population and grouping fields required by analysis.
  out <- file.path(root, cfg$input_manifest)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  write.csv(manifest, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  cat(sprintf(
    "Wrote analysis manifest with %d contours of %d reviewed specimens: %s\n",
    nrow(manifest),
    nrow(review),
    out
  ))
  if (any(!exists)) {
    warning(
      sum(!exists),
      " specimens lack extracted raw_contours and were omitted from this manifest; see ",
      cfg$contour_linkage_report_path
    )
  }
  cat("Next run: source(\"run_preprocessing_experiment.R\")\n")
  invisible(manifest)
}
