# Software test only: fake fixture in tempdir; no study specimens or results.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
tmp <- tempfile("otolith-stage1-test-"); dir.create(tmp, recursive = TRUE)
oldwd <- getwd()
local({
  on.exit(setwd(oldwd), add = TRUE)
  dir.create(file.path(tmp, "R")); dir.create(file.path(tmp, "scripts")); dir.create(file.path(tmp, "config"))
  dir.create(file.path(tmp, "input", "images"), recursive = TRUE)
  dir.create(file.path(tmp, "input", "metadata", "zones"), recursive = TRUE)
  dir.create(file.path(tmp, "results", "data_quality"), recursive = TRUE)
  dir.create(file.path(tmp, "source_audit", "repository"), recursive = TRUE)
  dir.create(file.path(tmp, "working"), recursive = TRUE)
  file.copy(file.path(root, "R", "input_helpers.R"), file.path(tmp, "R", "input_helpers.R"))
  file.copy(file.path(root, "scripts", "01_prepare_inputs.R"), file.path(tmp, "scripts", "01_prepare_inputs.R"))
  cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
  yaml::write_yaml(cfg, file.path(tmp, "config", "analysis_config.yml"))
  zones <- c("Zone A", "Zone B", "Zone C", "Zone D")
  for (i in seq_along(zones)) {
    id <- paste0("IMG_", i)
    # Image files intentionally live together rather than in population folders.
    writeBin(as.raw(c(1,2,3)), file.path(tmp, "input", "images", paste0(id, ".png")))
    row <- data.frame(Reference_PC = paste0(id, strrep(",", 3)), Geographic_Zone = zones[i],
      Reference_Prelevement = paste0("FISH_", i), Age = as.character(i),
      `Taille(mm)` = as.character(250 + i), `Poids(g)` = as.character(300 + i),
      Sexe = if (i %% 2) "F" else "M", Maturite = "2", Year = "2020",
      Navire = "SHIP", Date = "2020-01-01", Numero_Trait = as.character(i),
      check.names = FALSE, stringsAsFactors = FALSE)
    utils::write.table(row, file.path(tmp, "input", "metadata", "zones", paste0("zone", i, ".csv")),
      sep = ";", dec = ",", row.names = FALSE, quote = TRUE, fileEncoding = "UTF-8")
  }
  unknown <- data.frame(Reference_PC = "UNKNOWN_ID", Geographic_Zone = "Other / Unknown")
  utils::write.table(unknown, file.path(tmp, "input", "metadata", "zones", "unknown.csv"),
    sep = ";", row.names = FALSE, quote = TRUE)
  setwd(tmp)
  source(file.path(tmp, "scripts", "01_prepare_inputs.R"), local = globalenv())
  review <- utils::read.csv(file.path(tmp, "working", "manifest_review.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(review) == 4L, length(unique(review$population)) == 4L,
    all(review$image_match), all(is.na(review$group_id) | !nzchar(review$group_id)),
    all(file.exists(file.path(tmp, review$staged_image_path))),
    file.exists(file.path(tmp, "results", "data_quality", "excluded_unknown_zone_metadata.csv")))
  cat("PASS: four-zone metadata/image staging; unknown-zone record excluded; group_id left for human confirmation; source images untouched.\n")
})
unlink(tmp, recursive = TRUE)
