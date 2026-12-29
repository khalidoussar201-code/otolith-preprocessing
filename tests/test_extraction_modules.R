# Project authors: Omar Ben Cherif and Khalid Oussar

# Exercise the Stage 2 loader without opening a folder chooser or reading images.
local({
  extractor <- new.env(parent = globalenv())
  loaded <- character()
  extractor$source <- function(file, local) {
    stopifnot(isTRUE(local), file.exists(file))
    parse(file = file)
    loaded <<- c(loaded, basename(file))
    if (!basename(file) %in% c("setup.R", "run_batch.R")) {
      base::source(file, local = extractor)
    }
  }
  config <- yaml::read_yaml("config/analysis_config.yml")
  source(config$source_extraction_script, local = extractor)
  stopifnot(
    identical(loaded[1], "setup.R"),
    identical(tail(loaded, 1), "run_batch.R"),
    !anyDuplicated(loaded),
    setequal(
      loaded,
      setdiff(
        list.files("R/extraction", pattern = "[.]R$"),
        basename(config$source_extraction_script)
      )
    ),
    is.function(extractor$process_one),
    abs(extractor$signed_area(rbind(c(0, 0), c(1, 0), c(0, 1)))) == 0.5,
    !exists("process_one", envir = globalenv(), inherits = FALSE)
  )
  cat("PASS: extractor modules load in isolation and compute triangle area.\n")
})
