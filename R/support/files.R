# Project authors: Omar Ben Cherif and Khalid Oussar

software_credit <- "**Software authors** · Omar Ben Cherif and Khalid Oussar"

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}
write_csv <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, na = "")
}

resolve_path <- function(x, root) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", x)) x else file.path(root, x)
}

make_dirs <- function(root) {
  d <- file.path(
    root,
    c(
      "audit",
      "data_quality",
      "contours",
      "quality_control",
      "descriptors",
      "classification",
      "sensitivity",
      "figures",
      "reproducibility"
    )
  )
  invisible(lapply(d, ensure_dir))
  setNames(d, basename(d))
}
