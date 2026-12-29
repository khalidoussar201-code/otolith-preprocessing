# Project authors: Omar Ben Cherif and Khalid Oussar

bio_parse_numeric <- function(x) {
  z <- trimws(as.character(x))
  z[z %in% c("", "NA", "N/A", "-1")] <- NA_character_
  z <- gsub(",", ".", z, fixed = TRUE)
  suppressWarnings(as.numeric(z))
}

make_biological_design <- function(
  train_meta,
  test_meta,
  numeric_vars,
  categorical_vars
) {
  ntr <- nrow(train_meta)
  nte <- nrow(test_meta)
  nmat <- list()
  ctrain <- list()
  ctest <- list()
  for (v in numeric_vars) {
    if (!v %in% names(train_meta) || !v %in% names(test_meta)) {
      stop("Configured numeric biological field is missing: ", v)
    }
    tr <- bio_parse_numeric(train_meta[[v]])
    te <- bio_parse_numeric(test_meta[[v]])
    med <- if (any(is.finite(tr))) stats::median(tr[is.finite(tr)]) else 0
    tr[!is.finite(tr)] <- med
    te[!is.finite(te)] <- med
    nmat[[paste0("num_", make.names(v))]] <- tr
    # Include a missingness indicator using training-derived values; missingness may itself be informative.
    nmat[[paste0("missing_", make.names(v))]] <- as.numeric(
      !is.finite(bio_parse_numeric(train_meta[[v]]))
    )
    attr(nmat[[paste0("num_", make.names(v))]], "test") <- te
    attr(nmat[[paste0("missing_", make.names(v))]], "test") <- as.numeric(
      !is.finite(bio_parse_numeric(test_meta[[v]]))
    )
  }
  if (length(numeric_vars)) {
    trn <- do.call(cbind, lapply(nmat, identity))
    ten <- do.call(cbind, lapply(nmat, function(z) attr(z, "test")))
    colnames(trn) <- colnames(ten) <- names(nmat)
  } else {
    trn <- matrix(numeric(0), nrow = ntr, ncol = 0L)
    ten <- matrix(numeric(0), nrow = nte, ncol = 0L)
  }
  for (v in categorical_vars) {
    if (!v %in% names(train_meta) || !v %in% names(test_meta)) {
      stop("Configured categorical biological field is missing: ", v)
    }
    tr <- trimws(as.character(train_meta[[v]]))
    te <- trimws(as.character(test_meta[[v]]))
    tr[is.na(tr) | !nzchar(tr) | tr == "-1"] <- "__MISSING__"
    te[is.na(te) | !nzchar(te) | te == "-1"] <- "__MISSING__"
    lev <- unique(tr)
    if (!length(lev)) {
      lev <- "__MISSING__"
    }
    mode <- names(which.max(table(factor(tr, levels = lev))))[1L]
    unseen <- !te %in% lev
    te[unseen] <- mode
    dtr <- data.frame(z = factor(tr, levels = lev))
    dte <- data.frame(z = factor(te, levels = lev))
    mmtr <- stats::model.matrix(~ z - 1, data = dtr)
    mmte <- stats::model.matrix(~ z - 1, data = dte)
    colnames(mmtr) <- paste0("cat_", make.names(v), "_", make.names(lev))
    colnames(mmte) <- colnames(mmtr)
    ctrain[[v]] <- mmtr
    ctest[[v]] <- mmte
  }
  if (length(categorical_vars)) {
    ctr <- do.call(cbind, ctrain)
    cte <- do.call(cbind, ctest)
  } else {
    ctr <- matrix(numeric(0), nrow = ntr, ncol = 0L)
    cte <- matrix(numeric(0), nrow = nte, ncol = 0L)
  }
  list(train = cbind(trn, ctr), test = cbind(ten, cte))
}
