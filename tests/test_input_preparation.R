# Project authors: Omar Ben Cherif and Khalid Oussar

# Exercise the public metadata contract and the extractor's exact filename convention.
local({
  root <- getwd()
  tmp <- tempfile("otolith-stage1-test-")
  on.exit(
    {
      setwd(root)
      unlink(tmp, recursive = TRUE)
    },
    add = TRUE
  )
  for (dir in c(
    "R",
    "scripts",
    "config",
    "input/images",
    "input/metadata/zones"
  )) {
    dir.create(file.path(tmp, dir), recursive = TRUE)
  }
  stopifnot(file.copy("R/inputs", file.path(tmp, "R"), recursive = TRUE))
  for (path in c(
    "scripts/01_prepare_inputs.R",
    "scripts/03_build_analysis_manifest.R",
    "config/analysis_config.yml"
  )) {
    stopifnot(file.copy(path, file.path(tmp, path)))
  }
  setwd(tmp)
  csv <- function(data, name) {
    write.table(
      data,
      file.path("input/metadata/zones", name),
      sep = ";",
      dec = ",",
      row.names = FALSE
    )
  }
  csv(
    data.frame(
      image_id = "001",
      population = "North",
      group_id = "0007",
      length = 2.5
    ),
    "a.csv"
  )
  csv(
    data.frame(image_id = "img_B,,,", population = "South", group_id = "0008"),
    "b.csv"
  )
  csv(
    data.frame(image_id = "unknown", population = "Other / Unknown"),
    "unknown.csv"
  )
  for (name in c("001.png", "IMG_B.png")) {
    writeBin(as.raw(1:3), file.path("input/images", name))
  }
  source("scripts/01_prepare_inputs.R", local = new.env())
  path <- "working/manifest_review.csv"
  review <- read.csv(path, colClasses = "character")
  stopifnot(
    identical(review$specimen_id, c("001", "img_B")),
    identical(review$fish_reference_candidate, c("0007", "0008")),
    all(review$group_id == ""),
    review$fish_length_mm[1] == "2.5",
    all(file.exists(review$staged_image_path)),
    file.exists("results/data_quality/excluded_unknown_zone_metadata.csv")
  )
  stage3 <- function() {
    source("scripts/03_build_analysis_manifest.R", local = new.env())
  }
  stopifnot(inherits(try(stage3(), silent = TRUE), "try-error"))
  review$group_id <- review$fish_reference_candidate
  write.csv(review, path, row.names = FALSE)
  for (i in 1:2) {
    dir <- file.path(
      "working/extraction_project/Results/Contours",
      review$staged_population_folder[i],
      "csv/raw_contours"
    )
    dir.create(dir, recursive = TRUE)
    file.create(file.path(dir, c("001.csv", "IMG_B.csv")[i]))
  }
  stage3()
  m <- read.csv("input/manifest.csv", colClasses = "character")
  stopifnot(
    identical(m$specimen_id, review$specimen_id),
    identical(m$group_id, review$group_id),
    all(file.exists(m$contour_path))
  )
  cat(
    "PASS: identifier preservation, manual review, exact contour paths and unknown exclusion.\n"
  )
})
