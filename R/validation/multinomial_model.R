# Project authors: Omar Ben Cherif and Khalid Oussar

fit_predict_multinom <- function(x_train, y_train, x_test, decay, maxit, seed) {
  classes <- levels(y_train)
  if (!all(classes %in% as.character(y_train))) {
    stop("Training split lacks one or more classes")
  }
  means <- colMeans(x_train)
  sds <- apply(x_train, 2L, stats::sd)
  sds[!is.finite(sds) | sds <= 1e-12] <- 1
  xtr <- sweep(sweep(x_train, 2L, means, "-"), 2L, sds, "/")
  xte <- sweep(sweep(x_test, 2L, means, "-"), 2L, sds, "/")
  dtr <- as.data.frame(xtr, check.names = FALSE)
  dtr$y <- droplevels(y_train)
  dte <- as.data.frame(xte, check.names = FALSE)
  set.seed(seed)
  fit <- nnet::multinom(
    y ~ .,
    data = dtr,
    decay = decay,
    maxit = maxit,
    trace = FALSE,
    MaxNWts = max(10000L, (ncol(xtr) + 1L) * length(classes) + 100L),
    Hess = FALSE,
    summ = 0
  )
  if (!is.null(fit$convergence) && fit$convergence != 0) {
    stop("nnet::multinom did not converge; no alternate model was substituted")
  }
  pr <- tryCatch(
    stats::predict(fit, newdata = dte, type = "probs"),
    error = function(e) {
      stop(sprintf(
        "Prediction failed (ntrain=%d, ntest=%d, predictors=%d, network=%s): %s",
        nrow(xtr),
        nrow(xte),
        ncol(xtr),
        paste(fit$n, collapse = "/"),
        conditionMessage(e)
      ))
    }
  )
  if (is.null(dim(pr))) {
    if (length(classes) == 2L && length(pr) == nrow(x_test)) {
      pr <- cbind(1 - as.numeric(pr), as.numeric(pr))
      colnames(pr) <- classes
    } else if (length(pr) == nrow(x_test) * length(classes)) {
      pr <- matrix(
        as.numeric(pr),
        nrow = nrow(x_test),
        ncol = length(classes),
        byrow = TRUE
      )
      colnames(pr) <- classes
    } else {
      stop("Unexpected probability output dimensions from multinomial model")
    }
  }
  prob <- matrix(
    0,
    nrow = nrow(x_test),
    ncol = length(classes),
    dimnames = list(NULL, classes)
  )
  prob[, intersect(colnames(pr), classes)] <- pr[,
    intersect(colnames(pr), classes),
    drop = FALSE
  ]
  list(
    predicted = factor(
      classes[max.col(prob, ties.method = "first")],
      levels = classes
    ),
    probability = prob
  )
}

predict_fold <- function(
  fold,
  assignment,
  ids,
  groups,
  y,
  matrices,
  repetition,
  cfg
) {
  test <- which(assignment == fold)
  train <- which(assignment != fold)
  if (!length(test) || !length(train)) {
    stop("Empty training or test split")
  }
  if (length(intersect(groups[train], groups[test]))) {
    stop("Group split between train and test")
  }
  classes <- levels(y)
  rows <- lapply(seq_along(matrices), function(j) {
    X <- matrices[[j]]
    seed <- as.integer(cfg$random_seed) + repetition * 10000L + fold * 100L + j
    fit <- fit_predict_multinom(
      X[train, , drop = FALSE],
      y[train],
      X[test, , drop = FALSE],
      cfg$ridge_decay,
      cfg$max_iterations,
      seed
    )
    pred <- data.frame(
      specimen_id = ids[test],
      population_true = as.character(y[test]),
      population_predicted = as.character(fit$predicted),
      pipeline = names(matrices)[j],
      repetition = repetition,
      fold = fold,
      group_id = groups[test]
    )
    pred[paste0("prob_", make.names(classes, unique = TRUE))] <- as.data.frame(
      fit$probability
    )
    pred
  })
  do.call(rbind, rows)
}
