# Project authors: Omar Ben Cherif and Khalid Oussar

# Helpers for joining the four regional metadata tables to image files.
find_project_root <- function() {
  candidates <- unique(c(
    getwd(),
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  ))
  for (p in candidates) {
    if (file.exists(file.path(p, "config", "analysis_config.yml"))) {
      return(normalizePath(p, winslash = "/"))
    }
  }
  stop(
    "Open the .Rproj file and set the working directory to the project root before running this script."
  )
}

read_metadata_table <- function(
  path,
  delimiter = ";",
  decimal_mark = ",",
  id_cols = character()
) {
  if (!file.exists(path)) {
    stop("Metadata CSV not found: ", path)
  }
  # Preserve leading zeros without disabling decimal parsing for measurements.
  header <- names(utils::read.table(
    path,
    header = TRUE,
    sep = delimiter,
    nrows = 0L,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM"
  ))
  d <- utils::read.table(
    path,
    header = TRUE,
    sep = delimiter,
    dec = decimal_mark,
    colClasses = ifelse(header %in% id_cols, "character", NA_character_),
    quote = "\"",
    fill = TRUE,
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM",
    na.strings = c("", "NA")
  )
  if (!nrow(d)) {
    stop("Metadata file has no data rows: ", path)
  }
  d
}

clean_image_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub(",+$", "", x)
  x <- sub("\\.(jpg|jpeg|png|tif|tiff)$", "", x, ignore.case = TRUE)
  trimws(x)
}

slug_label <- function(x) {
  y <- iconv(as.character(x), from = "", to = "ASCII//TRANSLIT", sub = "")
  y <- gsub("[^A-Za-z0-9]+", "_", y)
  y <- gsub("^_+|_+$", "", y)
  ifelse(nzchar(y), y, "population")
}

parse_numeric_field <- function(x) {
  z <- trimws(as.character(x))
  z[z %in% c("", "-1", "NA", "N/A")] <- NA_character_
  z <- gsub(",", ".", z, fixed = TRUE)
  suppressWarnings(as.numeric(z))
}
