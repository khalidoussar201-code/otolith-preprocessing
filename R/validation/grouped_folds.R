# Project authors: Omar Ben Cherif and Khalid Oussar

make_fold_assignment <- function(
  population,
  group_id,
  k,
  seed,
  max_attempts = 100L
) {
  population <- as.character(population)
  group_id <- as.character(group_id)
  classes <- sort(unique(population))
  group_levels <- unique(group_id)
  class_group_n <- vapply(
    classes,
    function(cl) length(unique(group_id[population == cl])),
    integer(1)
  )
  k <- min(as.integer(k), min(class_group_n), length(group_levels))
  if (k < 2L) {
    stop(
      "Grouped validation requires at least two independent groups per population class; observed minimum = ",
      min(class_group_n)
    )
  }
  rows_by_group <- split(
    seq_along(group_id),
    factor(group_id, levels = group_levels)
  )
  gc <- do.call(
    rbind,
    lapply(rows_by_group, function(ix) {
      tabulate(match(population[ix], classes), nbins = length(classes))
    })
  )
  rownames(gc) <- group_levels
  group_sizes <- rowSums(gc)
  for (attempt in seq_len(max_attempts)) {
    set.seed(seed + attempt - 1L)
    tie <- stats::runif(length(group_levels))
    ord <- order(-group_sizes, -apply(gc, 1L, max), tie)
    fold_counts <- matrix(0, nrow = k, ncol = length(classes))
    fold_sizes <- numeric(k)
    assignment <- setNames(integer(length(group_levels)), group_levels)
    target <- colSums(gc) / k
    target_n <- sum(group_sizes) / k
    for (position in seq_along(ord)) {
      g <- ord[position]
      if (position <= k) {
        f <- position
        assignment[g] <- f
        fold_counts[f, ] <- fold_counts[f, ] + gc[g, ]
        fold_sizes[f] <- fold_sizes[f] + group_sizes[g]
        next
      }
      score <- vapply(
        seq_len(k),
        function(f) {
          # Compare changes in total loss across folds. Scoring only the chosen
          # fold after insertion can favor filling one fold while others stay empty.
          before <- fold_counts[f, ] - target
          class_loss <- sum(
            ((before + gc[g, ])^2 - before^2) / pmax(target, 1)^2
          )
          gap <- fold_sizes[f] - target_n
          size_loss <- ((gap + group_sizes[g])^2 - gap^2) / max(target_n, 1)^2
          class_loss + 0.2 * size_loss
        },
        numeric(1)
      )
      candidates <- which(score <= min(score) + 1e-12)
      f <- candidates[sample.int(length(candidates), 1L)]
      assignment[g] <- f
      fold_counts[f, ] <- fold_counts[f, ] + gc[g, ]
      fold_sizes[f] <- fold_sizes[f] + group_sizes[g]
    }
    row_fold <- unname(assignment[group_id])
    valid <- all(tabulate(row_fold, nbins = k) > 0L) &&
      all(vapply(
        seq_len(k),
        function(f) all(classes %in% population[row_fold != f]),
        logical(1)
      ))
    if (valid) {
      return(list(
        fold = row_fold,
        k = k,
        class_group_counts = class_group_n,
        attempt = attempt
      ))
    }
  }
  stop(
    "Unable to construct grouped folds with every population represented in each training split. Reduce requested_folds or review independent group/class support."
  )
}
