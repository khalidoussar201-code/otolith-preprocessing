# Project authors: Omar Ben Cherif and Khalid Oussar

read_xy <- function(path) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("x", "y") %in% names(d))) {
    stop("Contour CSV must contain numeric x and y columns: ", path)
  }
  xy <- as.matrix(d[, c("x", "y"), drop = FALSE])
  storage.mode(xy) <- "double"
  if (ncol(xy) != 2L || nrow(xy) < 3L || any(!is.finite(xy))) {
    stop("Invalid/non-finite contour coordinates: ", path)
  }
  xy
}
