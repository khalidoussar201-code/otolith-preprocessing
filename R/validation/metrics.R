# Project authors: Omar Ben Cherif and Khalid Oussar

score_predictions <- function(
  truth,
  predicted,
  classes,
  weights = rep(1, length(truth))
) {
  ok <- !is.na(truth) & !is.na(predicted) & is.finite(weights) & weights > 0
  truth <- factor(truth[ok], levels = classes)
  predicted <- factor(predicted[ok], levels = classes)
  weights <- weights[ok]
  weighted_cm <- matrix(
    0,
    nrow = length(classes),
    ncol = length(classes),
    dimnames = list(classes, classes)
  )
  for (i in seq_along(truth)) {
    weighted_cm[
      as.character(truth[i]),
      as.character(predicted[i])
    ] <- weighted_cm[as.character(truth[i]), as.character(predicted[i])] +
      weights[i]
  }
  support <- rowSums(weighted_cm)
  recall <- ifelse(support > 0, diag(weighted_cm) / pmax(support, 1), NA_real_)
  predicted_n <- colSums(weighted_cm)
  precision <- ifelse(
    predicted_n > 0,
    diag(weighted_cm) / pmax(predicted_n, 1),
    NA_real_
  )
  f1 <- ifelse(
    is.finite(precision + recall) & (precision + recall) > 0,
    2 * precision * recall / (precision + recall),
    0
  )
  supported <- support > 0
  c(
    balanced_accuracy = if (any(supported)) {
      mean(recall[supported])
    } else {
      NA_real_
    },
    macro_f1 = if (any(supported)) mean(f1[supported]) else NA_real_,
    accuracy = sum(diag(weighted_cm)) / max(sum(weighted_cm), 1),
    classes_present = sum(supported)
  )
}
