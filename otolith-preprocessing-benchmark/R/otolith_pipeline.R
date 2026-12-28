# Core functions for the reproducible otolith preprocessing experiment.
# Base R + yaml + nnet only. No input/source files are modified.

PIPELINES <- c("baseline_scale_retained", "smoothed_scale_retained", "shape_only", "smoothed_shape_only")

ensure_dir <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")

read_xy <- function(path) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("x", "y") %in% names(d))) stop("Contour CSV must contain numeric x and y columns: ", path)
  xy <- as.matrix(d[, c("x", "y"), drop = FALSE])
  storage.mode(xy) <- "double"
  if (ncol(xy) != 2L || nrow(xy) < 3L || any(!is.finite(xy))) stop("Invalid/non-finite contour coordinates: ", path)
  xy
}

clean_open_contour <- function(xy, tol = 1e-12) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  xy <- xy[apply(xy, 1L, function(z) all(is.finite(z))), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour has fewer than three finite vertices")
  if (sqrt(sum((xy[1L, ] - xy[nrow(xy), ])^2)) <= tol) xy <- xy[-nrow(xy), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour is degenerate after removing repeated closure point")
  keep <- c(TRUE, sqrt(rowSums((xy[-1L, , drop = FALSE] - xy[-nrow(xy), , drop = FALSE])^2)) > tol)
  xy <- xy[keep, , drop = FALSE]
  if (nrow(xy) > 2L && sqrt(sum((xy[1L, ] - xy[nrow(xy), ])^2)) <= tol) xy <- xy[-nrow(xy), , drop = FALSE]
  if (nrow(xy) < 3L) stop("Contour is degenerate after duplicate-point removal")
  xy
}

resample_closed <- function(xy, n = 256L) {
  xy <- clean_open_contour(xy)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  seg <- sqrt(rowSums(diff(closed)^2))
  keep <- c(TRUE, seg > 1e-12)
  closed <- closed[keep, , drop = FALSE]
  seg <- sqrt(rowSums(diff(closed)^2))
  if (length(seg) < 3L || any(!is.finite(seg)) || sum(seg) <= 0) stop("Contour perimeter is zero or invalid")
  cum <- c(0, cumsum(seg))
  target <- seq(0, tail(cum, 1L), length.out = as.integer(n) + 1L)[-(as.integer(n) + 1L)]
  out <- cbind(
    stats::approx(cum, closed[, 1L], xout = target, ties = "ordered", rule = 2)$y,
    stats::approx(cum, closed[, 2L], xout = target, ties = "ordered", rule = 2)$y
  )
  colnames(out) <- c("x", "y")
  out
}

signed_area <- function(xy) {
  x <- xy[, 1L]; y <- xy[, 2L]
  sum(x * c(y[-1L], y[1L]) - c(x[-1L], x[1L]) * y) / 2
}

periodic_moving_average <- function(xy, radius = 1L, passes = 1L) {
  out <- as.matrix(xy)
  n <- nrow(out)
  radius <- as.integer(radius); passes <- as.integer(passes)
  if (radius < 1L || passes < 1L || n <= 2L * radius + 1L) stop("Invalid periodic smoothing parameters")
  for (pass in seq_len(passes)) {
    old <- out
    out[,] <- 0
    offsets <- seq.int(-radius, radius)
    for (offset in offsets) {
      idx <- ((seq_len(n) - 1L + offset) %% n) + 1L
      out <- out + old[idx, , drop = FALSE]
    }
    out <- out / length(offsets)
  }
  colnames(out) <- c("x", "y")
  out
}

rms_radius <- function(xy) {
  centered <- sweep(as.matrix(xy), 2L, colMeans(xy), "-")
  sqrt(mean(rowSums(centered^2)))
}

# Same phase/orientation convention in every condition. Principal-axis rotation,
# deterministic eigenvector sign, positive winding and a major-axis extremum start
# remove translation, arbitrary rotation, traversal direction and cyclic start,
# but do not alter global scale.
canonicalize_contour <- function(xy, tol = 1e-10) {
  xy <- as.matrix(xy[, 1:2, drop = FALSE])
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  starts <- closed[-nrow(closed), , drop = FALSE]
  ends <- closed[-1L, , drop = FALSE]
  delta <- ends - starts
  seg_length <- sqrt(rowSums(delta^2))
  keep <- is.finite(seg_length) & seg_length > 1e-12
  starts <- starts[keep, , drop = FALSE]
  delta <- delta[keep, , drop = FALSE]
  seg_length <- seg_length[keep]
  total_length <- sum(seg_length)
  if (!is.finite(total_length) || total_length <= 0) stop("Cannot align a zero-perimeter contour")
  centre <- colSums((starts + delta / 2) * seg_length) / total_length
  z <- sweep(xy, 2L, centre, "-")
  zs <- sweep(starts, 2L, centre, "-")
  second_moment <- matrix(0, 2L, 2L)
  for (i in seq_len(nrow(zs))) {
    u <- zs[i, ]; v <- delta[i, ]
    second_moment <- second_moment + seg_length[i] * (tcrossprod(u) +
      (tcrossprod(u, v) + tcrossprod(v, u)) / 2 + tcrossprod(v) / 3)
  }
  eig <- eigen(second_moment / total_length, symmetric = TRUE)
  v <- eig$vectors[, 1L]
  proj <- as.numeric(z %*% v)
  vertex_weights <- (c(tail(seg_length, 1L), seg_length) + c(seg_length, head(seg_length, 1L))) / 2
  vertex_weights <- vertex_weights[seq_len(nrow(xy))]
  skew <- weighted.mean(proj^3, vertex_weights)
  sign_ambiguous <- abs(skew) <= tol * max(1, weighted.mean(abs(proj)^3, vertex_weights))
  if (!sign_ambiguous) {
    if (skew < 0) v <- -v
  } else {
    j <- which.max(abs(v))
    if (v[j] < 0) v <- -v
  }
  theta <- atan2(v[2L], v[1L])
  rot <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), nrow = 2L, byrow = TRUE)
  aligned <- z %*% rot
  colnames(aligned) <- c("x", "y")
  if (signed_area(aligned) < 0) aligned <- aligned[nrow(aligned):1L, , drop = FALSE]
  xmax <- max(aligned[, 1L])
  tied <- which(aligned[, 1L] >= xmax - tol * max(1, abs(xmax)))
  start <- tied[which.min(aligned[tied, 2L])]
  if (start > 1L) aligned <- aligned[c(seq.int(start, nrow(aligned)), seq_len(start - 1L)), , drop = FALSE]
  rownames(aligned) <- NULL
  list(xy = aligned, centroid_x = centre[1L], centroid_y = centre[2L],
       rms_before_scale_removal = rms_radius(aligned),
       axis_ratio = sqrt(max(eig$values[1L], 0) / max(eig$values[2L], .Machine$double.eps)),
       sign_ambiguous = sign_ambiguous)
}

prepare_condition <- function(raw_xy, smooth, remove_scale, cfg) {
  # Anchor phase and winding on the original polygon before resampling. If a
  # cyclic vertex shift is resampled first, the discrete sample grid shifts too.
  can <- canonicalize_contour(clean_open_contour(raw_xy))
  xy <- resample_closed(can$xy, cfg$point_count)
  xy <- sweep(xy, 2L, colMeans(xy), "-")
  if (isTRUE(smooth)) xy <- periodic_moving_average(xy, cfg$smoothing_radius, cfg$smoothing_passes)
  scale_value <- rms_radius(xy)
  if (!is.finite(scale_value) || scale_value <= .Machine$double.eps) stop("Non-positive or non-finite RMS radius")
  if (isTRUE(remove_scale)) xy <- xy / scale_value
  achieved_rms <- rms_radius(xy)
  list(xy = xy, original_rms = scale_value, achieved_rms = achieved_rms,
       axis_ratio = can$axis_ratio, sign_ambiguous = can$sign_ambiguous)
}

# Segment-length-weighted elliptic Fourier coefficients for a closed polygon.
# Convention: x(t)=sum[a_n cos(2*pi*n*t/T)+b_n sin(...)], and likewise y(c_n,d_n).
# Coordinates are centered and phase/orientation-aligned before this function.
polygon_efd <- function(xy, harmonics = 20L) {
  xy <- clean_open_contour(xy)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  delta <- diff(closed)
  dt <- sqrt(rowSums(delta^2))
  keep <- is.finite(dt) & dt > 1e-12
  delta <- delta[keep, , drop = FALSE]
  dt <- dt[keep]
  starts <- c(0, head(cumsum(dt), -1L))
  ends <- cumsum(dt)
  total <- sum(dt)
  if (!is.finite(total) || total <= 0) stop("EFD requires positive perimeter")
  out <- matrix(NA_real_, nrow = as.integer(harmonics), ncol = 4L,
                dimnames = list(NULL, c("a", "b", "c", "d")))
  slope_x <- delta[, 1L] / dt
  slope_y <- delta[, 2L] / dt
  for (h in seq_len(as.integer(harmonics))) {
    w0 <- 2 * pi * h * starts / total
    w1 <- 2 * pi * h * ends / total
    fac <- total / (2 * pi^2 * h^2)
    out[h, "a"] <- fac * sum(slope_x * (cos(w1) - cos(w0)))
    out[h, "b"] <- fac * sum(slope_x * (sin(w1) - sin(w0)))
    out[h, "c"] <- fac * sum(slope_y * (cos(w1) - cos(w0)))
    out[h, "d"] <- fac * sum(slope_y * (sin(w1) - sin(w0)))
  }
  out
}

efd_wide_row <- function(specimen_id, pipeline, xy, harmonics) {
  z <- polygon_efd(xy, harmonics)
  vals <- as.vector(t(z))
  nm <- unlist(lapply(seq_len(harmonics), function(h) paste0(c("a", "b", "c", "d"), "_h", sprintf("%02d", h))))
  d <- as.data.frame(as.list(vals), check.names = FALSE)
  names(d) <- nm
  d$specimen_id <- specimen_id
  d$pipeline <- pipeline
  d[, c("specimen_id", "pipeline", nm), drop = FALSE]
}

efd_long <- function(specimen_id, pipeline, xy, harmonics) {
  z <- polygon_efd(xy, harmonics)
  data.frame(specimen_id = specimen_id, pipeline = pipeline,
             harmonic = rep(seq_len(harmonics), each = 4L),
             coefficient = rep(c("a", "b", "c", "d"), times = harmonics),
             value = as.vector(t(z)), stringsAsFactors = FALSE)
}

polygon_geometry <- function(xy) {
  x <- xy[, 1L]; y <- xy[, 2L]
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  perimeter <- sum(sqrt(rowSums(diff(closed)^2)))
  area <- abs(signed_area(xy))
  centroid <- colMeans(xy)
  centered <- sweep(xy, 2L, centroid, "-")
  bbox_w <- diff(range(x)); bbox_h <- diff(range(y))
  data.frame(n_points = nrow(xy), centroid_x = centroid[1L], centroid_y = centroid[2L],
             area = area, perimeter = perimeter, bbox_width = bbox_w, bbox_height = bbox_h,
             aspect_ratio = bbox_w / max(bbox_h, .Machine$double.eps),
             rms_radius = sqrt(mean(rowSums(centered^2))), stringsAsFactors = FALSE)
}

self_intersects <- function(xy, tol = 1e-12) {
  # O(n^2) exact segment check, vectorized over candidate segments for each edge.
  n <- nrow(xy)
  if (n < 4L) return(FALSE)
  closed <- rbind(xy, xy[1L, , drop = FALSE])
  for (i in seq_len(n)) {
    if (i + 2L > n) next
    j <- seq.int(i + 2L, n)
    j <- j[!(i == 1L & j == n)]
    if (!length(j)) next
    a <- closed[i, ]; b <- closed[i + 1L, ]
    c1 <- closed[j, , drop = FALSE]; d1 <- closed[j + 1L, , drop = FALSE]
    bbox <- pmax(pmin(a[1L], b[1L]), pmin(c1[, 1L], d1[, 1L])) <= pmin(pmax(a[1L], b[1L]), pmax(c1[, 1L], d1[, 1L])) + tol &
      pmax(pmin(a[2L], b[2L]), pmin(c1[, 2L], d1[, 2L])) <= pmin(pmax(a[2L], b[2L]), pmax(c1[, 2L], d1[, 2L])) + tol
    if (!any(bbox)) next
    c1 <- c1[bbox, , drop = FALSE]; d1 <- d1[bbox, , drop = FALSE]
    cross <- function(u, v, w) (v[1L] - u[1L]) * (w[, 2L] - u[2L]) - (v[2L] - u[2L]) * (w[, 1L] - u[1L])
    o1 <- cross(a, b, c1); o2 <- cross(a, b, d1)
    o3 <- cross(c1, d1, matrix(a, nrow = nrow(c1), ncol = 2L, byrow = TRUE))
    o4 <- cross(c1, d1, matrix(b, nrow = nrow(c1), ncol = 2L, byrow = TRUE))
    if (any(o1 * o2 < -tol & o3 * o4 < -tol)) return(TRUE)
  }
  FALSE
}

contour_displacement <- function(base, other) {
  d <- sqrt(rowSums((base - other)^2))
  c(mean_displacement = mean(d), q95_displacement = unname(stats::quantile(d, .95)),
    max_displacement = max(d))
}

resolve_path <- function(x, root) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", x)) x else file.path(root, x)
}

make_fold_assignment <- function(population, group_id, k, seed, max_attempts = 100L) {
  population <- as.character(population); group_id <- as.character(group_id)
  classes <- sort(unique(population))
  group_levels <- unique(group_id)
  class_group_n <- vapply(classes, function(cl) length(unique(group_id[population == cl])), integer(1))
  k <- min(as.integer(k), min(class_group_n), length(group_levels))
  if (k < 2L) stop("Grouped validation requires at least two independent groups per population class; observed minimum = ", min(class_group_n))
  rows_by_group <- split(seq_along(group_id), factor(group_id, levels = group_levels))
  gc <- do.call(rbind, lapply(rows_by_group, function(ix) tabulate(match(population[ix], classes), nbins = length(classes))))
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
      score <- vapply(seq_len(k), function(f) {
        after <- fold_counts[f, ] + gc[g, ]
        class_loss <- sum(((after - target) / pmax(target, 1))^2)
        size_loss <- ((fold_sizes[f] + group_sizes[g] - target_n) / max(target_n, 1))^2
        class_loss + 0.2 * size_loss
      }, numeric(1))
      candidates <- which(score <= min(score) + 1e-12)
      f <- sample(candidates, 1L)
      assignment[g] <- f
      fold_counts[f, ] <- fold_counts[f, ] + gc[g, ]
      fold_sizes[f] <- fold_sizes[f] + group_sizes[g]
    }
    row_fold <- unname(assignment[group_id])
    valid <- all(tabulate(row_fold, nbins = k) > 0L) &&
      all(vapply(seq_len(k), function(f) all(classes %in% population[row_fold != f]), logical(1)))
    if (valid) return(list(fold = row_fold, k = k, class_group_counts = class_group_n, attempt = attempt))
  }
  stop("Unable to construct grouped folds with every population represented in each training split. Reduce requested_folds or review independent group/class support.")
}

score_predictions <- function(truth, predicted, classes, weights = rep(1, length(truth))) {
  ok <- !is.na(truth) & !is.na(predicted) & is.finite(weights) & weights > 0
  truth <- factor(truth[ok], levels = classes)
  predicted <- factor(predicted[ok], levels = classes)
  weights <- weights[ok]
  cm <- table(truth, predicted) # unweighted records
  weighted_cm <- matrix(0, nrow = length(classes), ncol = length(classes), dimnames = list(classes, classes))
  for (i in seq_along(truth)) weighted_cm[as.character(truth[i]), as.character(predicted[i])] <- weighted_cm[as.character(truth[i]), as.character(predicted[i])] + weights[i]
  support <- rowSums(weighted_cm)
  recall <- ifelse(support > 0, diag(weighted_cm) / pmax(support, 1), NA_real_)
  predicted_n <- colSums(weighted_cm)
  precision <- ifelse(predicted_n > 0, diag(weighted_cm) / pmax(predicted_n, 1), NA_real_)
  f1 <- ifelse(is.finite(precision + recall) & (precision + recall) > 0, 2 * precision * recall / (precision + recall), 0)
  supported <- support > 0
  c(balanced_accuracy = if (any(supported)) mean(recall[supported]) else NA_real_,
    macro_f1 = if (any(supported)) mean(f1[supported]) else NA_real_,
    accuracy = sum(diag(weighted_cm)) / max(sum(weighted_cm), 1),
    classes_present = sum(supported))
}

fit_predict_multinom <- function(x_train, y_train, x_test, decay, maxit, seed) {
  classes <- levels(y_train)
  if (!all(classes %in% as.character(y_train))) stop("Training split lacks one or more classes")
  means <- colMeans(x_train)
  sds <- apply(x_train, 2L, stats::sd)
  sds[!is.finite(sds) | sds <= 1e-12] <- 1
  xtr <- sweep(sweep(x_train, 2L, means, "-"), 2L, sds, "/")
  xte <- sweep(sweep(x_test, 2L, means, "-"), 2L, sds, "/")
  dtr <- as.data.frame(xtr, check.names = FALSE)
  dtr$y <- droplevels(y_train)
  dte <- as.data.frame(xte, check.names = FALSE)
  set.seed(seed)
  fit <- nnet::multinom(y ~ ., data = dtr, decay = decay, maxit = maxit,
                        trace = FALSE, MaxNWts = max(10000L, (ncol(xtr) + 1L) * length(classes) + 100L),
                        Hess = FALSE, summ = 0)
  if (!is.null(fit$convergence) && fit$convergence != 0) stop("nnet::multinom did not converge; no alternate model was substituted")
  pr <- tryCatch(stats::predict(fit, newdata = dte, type = "probs"), error = function(e) {
    stop(sprintf("Prediction failed (ntrain=%d, ntest=%d, predictors=%d, network=%s): %s",
      nrow(xtr), nrow(xte), ncol(xtr), paste(fit$n, collapse = "/"), conditionMessage(e)))
  })
  if (is.null(dim(pr))) {
    if (length(classes) == 2L && length(pr) == nrow(x_test)) {
      pr <- cbind(1 - as.numeric(pr), as.numeric(pr)); colnames(pr) <- classes
    } else if (length(pr) == nrow(x_test) * length(classes)) {
      pr <- matrix(as.numeric(pr), nrow = nrow(x_test), ncol = length(classes), byrow = TRUE)
      colnames(pr) <- classes
    } else {
      stop("Unexpected probability output dimensions from multinomial model")
    }
  }
  prob <- matrix(0, nrow = nrow(x_test), ncol = length(classes), dimnames = list(NULL, classes))
  prob[, intersect(colnames(pr), classes)] <- pr[, intersect(colnames(pr), classes), drop = FALSE]
  list(predicted = factor(classes[max.col(prob, ties.method = "first")], levels = classes), probability = prob)
}

make_dirs <- function(root) {
  d <- file.path(root, c("audit", "data_quality", "contours", "quality_control", "descriptors", "classification", "sensitivity", "figures", "reproducibility"))
  invisible(lapply(d, ensure_dir))
  setNames(d, basename(d))
}

run_synthetic_tests <- function(cfg, out_dir) {
  ensure_dir(out_dir)
  t <- seq(0, 2 * pi, length.out = 513L)[-513L]
  r <- 1 + .12 * cos(3 * t) + .045 * sin(5 * t) + .025 * cos(7 * t)
  base <- cbind(2.2 * r * cos(t), 1.25 * r * sin(t))
  transformed <- base[c(87:512, 1:86), , drop = FALSE]
  angle <- .71
  rot <- matrix(c(cos(angle), -sin(angle), sin(angle), cos(angle)), 2L, byrow = TRUE)
  transformed <- sweep(transformed %*% rot, 2L, c(83, -41), "+")
  reverse_start <- transformed[nrow(transformed):1L, , drop = FALSE]
  a <- prepare_condition(base, FALSE, FALSE, cfg)
  b <- prepare_condition(transformed, FALSE, FALSE, cfg)
  c0 <- prepare_condition(base * 3.7 + matrix(c(10, 4), nrow(base), 2L, byrow = TRUE), FALSE, FALSE, cfg)
  d <- prepare_condition(base, FALSE, TRUE, cfg)
  e <- prepare_condition(base * 3.7, FALSE, TRUE, cfg)
  f <- prepare_condition(reverse_start, FALSE, FALSE, cfg)
  raw_efd <- polygon_efd(a$xy, cfg$harmonics)
  scaled_efd <- polygon_efd(c0$xy, cfg$harmonics)
  shape_efd <- polygon_efd(d$xy, cfg$harmonics)
  shape_scaled_efd <- polygon_efd(e$xy, cfg$harmonics)
  smooth <- prepare_condition(base, TRUE, FALSE, cfg)
  simple_polygon <- rbind(c(0,0),c(2,0),c(2,1),c(0,1))
  bow_tie <- rbind(c(0,0),c(1,1),c(0,1),c(1,0))
  test <- data.frame(
    test = c("translation_rotation_phase_invariance", "traversal_reversal_invariance", "scale_retaining_efd_scales_linearly", "shape_only_efd_scale_invariance", "rms_normalization_equals_one", "no_double_normalization_scale_kept", "periodic_smoothing_changes_geometry", "fixed_point_and_harmonic_dimensions", "simple_polygon_passes_intersection_check", "bow_tie_fails_intersection_check"),
    passed = c(max(abs(a$xy - b$xy)) < 1e-7, max(abs(a$xy - f$xy)) < 1e-7,
               max(abs(scaled_efd - 3.7 * raw_efd)) < 1e-7,
               max(abs(shape_efd - shape_scaled_efd)) < 1e-7,
               abs(d$achieved_rms - 1) < 1e-10,
               abs(a$achieved_rms - 1) > 0.1,
               max(abs(a$xy - smooth$xy)) > 1e-5,
               nrow(a$xy) == cfg$point_count && nrow(raw_efd) == cfg$harmonics && ncol(raw_efd) == 4L,
               !self_intersects(simple_polygon), self_intersects(bow_tie)),
    details = c(sprintf("max canonical-coordinate delta=%g", max(abs(a$xy-b$xy))),
                sprintf("max reversed-traversal delta=%g", max(abs(a$xy-f$xy))),
                sprintf("max EFD scaling residual=%g", max(abs(scaled_efd-3.7*raw_efd))),
                sprintf("max normalized EFD residual=%g", max(abs(shape_efd-shape_scaled_efd))),
                sprintf("normalized RMS=%0.12f", d$achieved_rms),
                sprintf("retained RMS=%0.6f", a$achieved_rms),
                sprintf("max smoothed coordinate change=%g", max(abs(a$xy-smooth$xy))),
                sprintf("points=%d; harmonics=%d; coefficients/harmonic=%d", nrow(a$xy), nrow(raw_efd), ncol(raw_efd)),
                "simple rectangle", "crossing diagonals"),
    stringsAsFactors = FALSE)
  write_csv(test, file.path(out_dir, "synthetic_self_test_results.csv"))
  if (!all(test$passed)) stop("One or more synthetic numerical checks failed")
  test
}

write_runtime_info <- function(out_dir, cfg, log_lines) {
  ensure_dir(out_dir)
  writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "session_info.txt"))
  pkgs <- c("yaml", "nnet")
  pv <- data.frame(package = pkgs, version = vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1)), stringsAsFactors = FALSE)
  write_csv(pv, file.path(out_dir, "package_versions.csv"))
  params <- data.frame(parameter = names(cfg), value = vapply(cfg, function(x) paste(unlist(x), collapse = ";"), character(1)), stringsAsFactors = FALSE)
  write_csv(params, file.path(out_dir, "processing_parameters.csv"))
  writeLines(log_lines, file.path(out_dir, "run_log.txt"))
}

process_manifest_row <- function(row, cfg, root, calibrated) {
  xy <- read_xy(row[[cfg$contour_path_col]])
  if (isTRUE(calibrated)) {
    xy[, 1L] <- xy[, 1L] * as.numeric(row[[cfg$pixel_size_x_col]])
    xy[, 2L] <- xy[, 2L] * as.numeric(row[[cfg$pixel_size_y_col]])
  }
  cond <- vector("list", 4L); names(cond) <- PIPELINES
  for (nm in PIPELINES) {
    sm <- nm %in% c("smoothed_scale_retained", "smoothed_shape_only")
    rm <- nm %in% c("shape_only", "smoothed_shape_only")
    cond[[nm]] <- prepare_condition(xy, sm, rm, cfg)
  }
  cond
}

build_specimen_results <- function(manifest, cfg, root, calibrated) {
  ids <- as.character(manifest[[cfg$specimen_id_col]])
  all_contours <- list(); qc <- list(); efd_w <- list(); efd_l <- list(); geom <- list(); failures <- list()
  tracker <- progress_tracker(length(ids), "contour/features", as.numeric(cfg$progress_interval_seconds %||% 5))
  for (i in seq_len(nrow(manifest))) {
    id <- ids[i]
    tryCatch({
      raw <- read_xy(manifest[[cfg$contour_path_col]][i])
      if (isTRUE(calibrated)) {
        raw[, 1L] <- raw[, 1L] * as.numeric(manifest[[cfg$pixel_size_x_col]][i])
        raw[, 2L] <- raw[, 2L] * as.numeric(manifest[[cfg$pixel_size_y_col]][i])
      }
      conditions <- lapply(PIPELINES, function(nm) prepare_condition(raw,
        nm %in% c("smoothed_scale_retained", "smoothed_shape_only"),
        nm %in% c("shape_only", "smoothed_shape_only"), cfg))
      names(conditions) <- PIPELINES
      base <- conditions[[PIPELINES[1L]]]$xy
      smooth_ret <- conditions[[PIPELINES[2L]]]$xy
      for (nm in PIPELINES) {
        z <- conditions[[nm]]
        xy <- z$xy
        g <- polygon_geometry(xy)
        delta <- contour_displacement(base, xy)
        row <- data.frame(specimen_id = id, pipeline = nm, original_rms_radius = z$original_rms,
                          achieved_rms_radius = z$achieved_rms, pca_axis_ratio = z$axis_ratio,
                          pca_sign_ambiguous = z$sign_ambiguous,
                          normalized_scale_check = if (nm %in% c("shape_only", "smoothed_shape_only")) abs(z$achieved_rms - 1) else NA_real_,
                          area_change_vs_baseline = g$area / max(polygon_geometry(base)$area, .Machine$double.eps) - 1,
                          perimeter_change_vs_baseline = g$perimeter / max(polygon_geometry(base)$perimeter, .Machine$double.eps) - 1,
                          mean_point_displacement_vs_baseline = delta["mean_displacement"],
                          q95_point_displacement_vs_baseline = delta["q95_displacement"],
                          max_point_displacement_vs_baseline = delta["max_displacement"],
                          self_intersection_checked = nm %in% c(PIPELINES[1L], PIPELINES[2L]),
                          self_intersection = if (nm %in% c(PIPELINES[1L], PIPELINES[2L])) self_intersects(xy) else NA,
                          stringsAsFactors = FALSE)
        row <- cbind(row, g)
        qc[[length(qc) + 1L]] <- row
        geom[[length(geom) + 1L]] <- row
        pts <- data.frame(specimen_id = id, pipeline = nm, point_index = seq_len(nrow(xy)), x = xy[,1L], y = xy[,2L], stringsAsFactors = FALSE)
        all_contours[[length(all_contours) + 1L]] <- pts
        efd_w[[length(efd_w) + 1L]] <- efd_wide_row(id, nm, xy, cfg$harmonics)
        efd_l[[length(efd_l) + 1L]] <- efd_long(id, nm, xy, cfg$harmonics)
      }
    }, error = function(e) {
      failures[[length(failures) + 1L]] <<- data.frame(specimen_id = id, contour_path = manifest[[cfg$contour_path_col]][i],
        stage = "contour_processing", reason = conditionMessage(e), stringsAsFactors = FALSE)
    })
    tracker$tick(detail = paste0("current=", ids[i]))
  }
  tracker$finish("contour/features completed")
  list(contours = if (length(all_contours)) do.call(rbind, all_contours) else data.frame(),
       qc = if (length(qc)) do.call(rbind, qc) else data.frame(),
       efd_wide = if (length(efd_w)) do.call(rbind, efd_w) else data.frame(),
       efd_long = if (length(efd_l)) do.call(rbind, efd_l) else data.frame(),
       failures = if (length(failures)) do.call(rbind, failures) else data.frame())
}

plot_geometry_qc <- function(qc, figures_dir) {
  png(file.path(figures_dir, "contour_geometry_changes.png"), width = 1400, height = 900, res = 140)
  par(mfrow = c(2,2), mar = c(5,4,3,1))
  for (v in c("area_change_vs_baseline", "perimeter_change_vs_baseline", "mean_point_displacement_vs_baseline", "max_point_displacement_vs_baseline")) {
    boxplot(qc[[v]] ~ factor(qc$pipeline, levels = PIPELINES), las = 2, ylab = v, xlab = "Pipeline", main = v, outline = FALSE)
    abline(h = 0, col = "firebrick", lty = 2)
  }
  dev.off()
  shape <- qc[qc$pipeline %in% c("shape_only", "smoothed_shape_only"), , drop = FALSE]
  png(file.path(figures_dir, "scale_normalization_checks.png"), width = 1200, height = 800, res = 140)
  plot(seq_len(nrow(shape)), shape$achieved_rms_radius, pch = 16, cex = .55,
       xlab = "Shape-only specimen rows", ylab = "Achieved RMS radius", main = "RMS-radius normalization check")
  abline(h = 1, col = "firebrick", lty = 2, lwd = 2)
  dev.off()
}

write_contour_overlay_pdf <- function(contours, manifest, cfg, path, max_examples = 12L) {
  ids <- unique(contours$specimen_id)
  if (!length(ids)) return(FALSE)
  set.seed(cfg$random_seed)
  population_by_id <- setNames(as.character(manifest[[cfg$population_col]]), as.character(manifest[[cfg$specimen_id_col]]))
  by_population <- split(ids, population_by_id[ids])
  quota <- max(1L, ceiling(max_examples / length(by_population)))
  ids <- unlist(lapply(by_population, function(z) sample(z, min(length(z), quota))), use.names = FALSE)
  if (length(ids) > max_examples) ids <- sample(ids, max_examples)
  pdf(path, width = 8.2, height = 6.2, onefile = TRUE)
  for (id in ids) {
    d <- contours[contours$specimen_id == id, , drop = FALSE]
    a <- d[d$pipeline == PIPELINES[1L], ]; b <- d[d$pipeline == PIPELINES[2L], ]
    lim <- range(c(a$x, a$y, b$x, b$y)); pad <- diff(lim) * .1
    if (!is.finite(pad) || pad == 0) pad <- 1
    plot(a$x, a$y, type = "l", asp = 1, col = "#2166AC", lwd = 2,
         xlim = range(c(a$x,b$x)) + c(-pad,pad), ylim = range(c(a$y,b$y)) + c(-pad,pad),
         xlab = "x (calibrated unit if complete calibration is available; otherwise pixels)", ylab = "y",
         main = paste("Baseline vs periodic smoothing -", id))
    lines(b$x, b$y, col = "#B2182B", lwd = 2, lty = 2)
    legend("topright", c("Baseline", "Smoothed"), col = c("#2166AC", "#B2182B"), lty = c(1,2), bty = "n")
    mtext("Contour-only comparison; source image was not supplied to the downstream experiment.", side = 1, line = 4, cex = .7)
  }
  dev.off()
  TRUE
}

run_classification <- function(manifest, efd_wide, cfg, out_dirs) {
  meta <- manifest
  ids <- as.character(meta[[cfg$specimen_id_col]])
  classes <- sort(unique(as.character(meta[[cfg$population_col]])))
  group <- as.character(meta[[cfg$group_id_col]])
  wide <- efd_wide
  features <- grep("^[abcd]_h[0-9]+$", names(wide), value = TRUE)
  if (!length(features)) stop("No EFD descriptor columns available")
  # Identical complete specimen set across all four conditions.
  count <- table(wide$specimen_id, wide$pipeline)
  good_ids <- rownames(count)[apply(count[, PIPELINES, drop = FALSE] == 1L, 1L, all)]
  meta <- meta[match(good_ids, ids), , drop = FALSE]
  if (anyNA(meta[[cfg$specimen_id_col]])) stop("Descriptor/metadata join lost specimen identities")
  y_all <- factor(as.character(meta[[cfg$population_col]]), levels = classes)
  grp_all <- as.character(meta[[cfg$group_id_col]])
  if (anyNA(y_all) || anyNA(grp_all) || any(!nzchar(grp_all))) stop("Population/group labels must be present for all classified specimens")
  min_groups <- min(vapply(classes, function(cl) length(unique(grp_all[y_all == cl])), integer(1)))
  folds <- min(as.integer(cfg$requested_folds), min_groups)
  if (folds < 2L) stop("Cannot classify: fewer than two independent groups in at least one population class")
  prediction_rows <- list(); fold_rows <- list(); metric_rows <- list(); cm_rows <- list()
  total_tasks <- as.integer(cfg$repetitions) * folds * length(PIPELINES)
  cls_tracker <- progress_tracker(total_tasks, "classification", as.numeric(cfg$progress_interval_seconds %||% 5))
  for (rep in seq_len(as.integer(cfg$repetitions))) {
    assn <- make_fold_assignment(as.character(y_all), grp_all, folds,
                                 as.integer(cfg$random_seed) + rep * 1000L)
    for (fold in seq_len(assn$k)) {
      test <- which(assn$fold == fold); train <- which(assn$fold != fold)
      if (!length(test) || !length(train)) stop(sprintf("Invalid grouped split at repetition %d fold %d/%d (test=%d, train=%d; fold sizes: %s)",
        rep, fold, assn$k, length(test), length(train), paste(as.integer(table(factor(assn$fold, levels=seq_len(assn$k)))), collapse=",")))
      if (length(intersect(unique(grp_all[train]), unique(grp_all[test])))) stop("Leakage detected: a group is split between train and test")
      if (!all(classes %in% as.character(y_all[train]))) stop("Training fold missing one or more population classes")
      fold_rows[[length(fold_rows)+1L]] <- data.frame(specimen_id = as.character(meta[[cfg$specimen_id_col]]),
        repetition = rep, fold = assn$fold, group_id = grp_all,
        stringsAsFactors = FALSE)
      for (pipe in PIPELINES) {
        part <- wide[wide$pipeline == pipe, , drop = FALSE]
        part <- part[match(as.character(meta[[cfg$specimen_id_col]]), part$specimen_id), , drop = FALSE]
        X <- as.matrix(part[, features, drop = FALSE]); storage.mode(X) <- "double"
        if (any(!is.finite(X))) stop("Non-finite EFD predictors; common specimen set must be complete")
        fitpred <- fit_predict_multinom(X[train,,drop=FALSE], y_all[train], X[test,,drop=FALSE], cfg$ridge_decay,
          cfg$max_iterations, as.integer(cfg$random_seed) + rep * 10000L + fold * 100L + match(pipe, PIPELINES))
        pred <- data.frame(specimen_id = as.character(meta[[cfg$specimen_id_col]][test]),
          population_true = as.character(y_all[test]), population_predicted = as.character(fitpred$predicted),
          pipeline = pipe, repetition = rep, fold = fold, group_id = grp_all[test], stringsAsFactors = FALSE)
        prob_names <- paste0("prob_", make.names(classes, unique = TRUE))
        for (j in seq_along(classes)) pred[[prob_names[j]]] <- fitpred$probability[, classes[j]]
        prediction_rows[[length(prediction_rows)+1L]] <- pred
        cls_tracker$tick(detail = paste0("rep=", rep, ", fold=", fold, ", condition=", pipe))
      }
    }
  }
  cls_tracker$finish("classification completed")
  pred <- do.call(rbind, prediction_rows)
  fold_df <- unique(do.call(rbind, fold_rows))
  for (rep in seq_len(as.integer(cfg$repetitions))) for (pipe in PIPELINES) {
    d <- pred[pred$repetition == rep & pred$pipeline == pipe, , drop = FALSE]
    sc <- score_predictions(d$population_true, d$population_predicted, classes)
    metric_rows[[length(metric_rows)+1L]] <- data.frame(pipeline=pipe, repetition=rep, as.list(sc), stringsAsFactors=FALSE)
    cm <- as.data.frame(table(factor(d$population_true,levels=classes), factor(d$population_predicted,levels=classes)), stringsAsFactors=FALSE)
    names(cm) <- c("population_true","population_predicted","n")
    cm$pipeline <- pipe; cm$repetition <- rep; cm_rows[[length(cm_rows)+1L]] <- cm
  }
  metrics <- do.call(rbind, metric_rows)
  cm_all <- do.call(rbind, cm_rows)
  avg <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy, classes_present) ~ pipeline, data=metrics,
    FUN=function(x) mean(x,na.rm=TRUE))
  sdtab <- aggregate(cbind(balanced_accuracy, macro_f1, accuracy) ~ pipeline, data=metrics,
    FUN=function(x) stats::sd(x,na.rm=TRUE))
  names(sdtab)[-1L] <- paste0(names(sdtab)[-1L],"_sd_across_repetitions")
  summary <- merge(avg,sdtab,by="pipeline")
  class_rows <- list()
  for (pipe in PIPELINES) for (cl in classes) {
    d <- pred[pred$pipeline==pipe & pred$population_true==cl,]
    rec_by_rep <- vapply(seq_len(as.integer(cfg$repetitions)), function(r) {
      z <- d[d$repetition==r,]; mean(z$population_predicted==cl)
    }, numeric(1))
    class_rows[[length(class_rows)+1L]] <- data.frame(pipeline=pipe,population=cl,
      recall_mean=mean(rec_by_rep),recall_sd_across_repetitions=stats::sd(rec_by_rep),n_specimens=length(unique(d$specimen_id)),stringsAsFactors=FALSE)
  }
  class_perf <- do.call(rbind,class_rows)
  # Cluster bootstrap, retaining all repeated-CV predictions and their pairing.
  groups <- unique(pred$group_id); B <- as.integer(cfg$bootstrap_replicates)
  set.seed(as.integer(cfg$bootstrap_seed))
  boot_rows <- list()
  contrasts <- list(
    smoothing_when_scale_retained=c("smoothed_scale_retained","baseline_scale_retained"),
    scale_removal_without_smoothing=c("shape_only","baseline_scale_retained"),
    smoothing_after_scale_removal=c("smoothed_shape_only","shape_only"),
    scale_removal_when_smoothed=c("smoothed_shape_only","smoothed_scale_retained"))
  for (b in seq_len(B)) {
    draw <- sample(groups, length(groups), replace=TRUE)
    w <- table(factor(draw, levels=groups))
    if (any(w==0)) { # ordinary cluster bootstrap permits omitted groups
      names(w) <- groups
    }
    stat <- matrix(NA_real_, nrow=length(PIPELINES), ncol=2L, dimnames=list(PIPELINES,c("balanced_accuracy","macro_f1")))
    rep_stats <- array(NA_real_, dim=c(as.integer(cfg$repetitions),length(PIPELINES),2L),
                       dimnames=list(NULL,PIPELINES,c("balanced_accuracy","macro_f1")))
    valid <- TRUE
    for (r in seq_len(as.integer(cfg$repetitions))) for (p in PIPELINES) {
      d <- pred[pred$repetition==r & pred$pipeline==p,]
      weights <- as.numeric(w[match(d$group_id,groups)])
      sc <- score_predictions(d$population_true,d$population_predicted,classes,weights)
      rep_stats[r,p,] <- sc[c("balanced_accuracy","macro_f1")]
      if (any(!is.finite(rep_stats[r,p,])) || sc["classes_present"] < length(classes)) valid <- FALSE
    }
    if (!valid) next
    stat <- apply(rep_stats,c(2,3),mean)
    for (contrast in names(contrasts)) for (metric in c("balanced_accuracy","macro_f1")) {
      effect <- if (contrast == "smoothing_by_scale_interaction") NA_real_ else stat[contrasts[[contrast]][1L],metric]-stat[contrasts[[contrast]][2L],metric]
      boot_rows[[length(boot_rows)+1L]] <- data.frame(replicate=b,contrast=contrast,metric=metric,effect=effect)
    }
    for (metric in c("balanced_accuracy","macro_f1")) {
      interaction <- (stat["smoothed_shape_only",metric]-stat["shape_only",metric]) -
        (stat["smoothed_scale_retained",metric]-stat["baseline_scale_retained",metric])
      boot_rows[[length(boot_rows)+1L]] <- data.frame(replicate=b,contrast="smoothing_by_scale_interaction",metric=metric,effect=interaction)
    }
  }
  boot <- if(length(boot_rows)) do.call(rbind,boot_rows) else data.frame()
  # Point estimates from averages over the repeated, matched outer predictions.
  est <- setNames(summary$balanced_accuracy,summary$pipeline)
  f1est <- setNames(summary$macro_f1,summary$pipeline)
  comp_rows <- list()
  contrast_list <- c(contrasts,list(smoothing_by_scale_interaction=c("interaction","interaction")))
  for (co in names(contrast_list)) for (met in c("balanced_accuracy","macro_f1")) {
    if (co == "smoothing_by_scale_interaction") {
      estimate <- if(met=="balanced_accuracy") (est["smoothed_shape_only"]-est["shape_only"])-(est["smoothed_scale_retained"]-est["baseline_scale_retained"]) else (f1est["smoothed_shape_only"]-f1est["shape_only"])-(f1est["smoothed_scale_retained"]-f1est["baseline_scale_retained"])
      base_est <- if(met=="balanced_accuracy") est["smoothed_scale_retained"]-est["baseline_scale_retained"] else f1est["smoothed_scale_retained"]-f1est["baseline_scale_retained"]
      alt_est <- if(met=="balanced_accuracy") est["smoothed_shape_only"]-est["shape_only"] else f1est["smoothed_shape_only"]-f1est["shape_only"]
    } else {
      base_nm <- contrast_list[[co]][2L]; alt_nm <- contrast_list[[co]][1L]
      vv <- if(met=="balanced_accuracy") est else f1est
      base_est <- vv[base_nm]; alt_est <- vv[alt_nm]; estimate <- alt_est-base_est
    }
    bd <- boot[boot$contrast==co & boot$metric==met,"effect"]
    ci <- if(length(bd)>=20L) stats::quantile(bd,c(.025,.975),na.rm=TRUE,names=FALSE) else c(NA_real_,NA_real_)
    comp_rows[[length(comp_rows)+1L]] <- data.frame(contrast=co,metric=met,baseline_or_reference_estimate=as.numeric(base_est),
      alternative_or_comparison_estimate=as.numeric(alt_est),paired_effect=as.numeric(estimate),ci_lower=ci[1L],ci_upper=ci[2L],
      uncertainty_method="paired independent-group bootstrap of held-out predictions; percentile 95% interval",
      bootstrap_valid_replicates=length(bd),bootstrap_requested=B,
      limitation="Conditional on fitted repeated-CV out-of-fold predictions; does not include full retraining variability",stringsAsFactors=FALSE)
  }
  comparisons <- do.call(rbind,comp_rows)
  list(predictions=pred,folds=fold_df,metrics=metrics,summary=summary,confusion=cm_all,class_specific=class_perf,comparisons=comparisons)
}

write_classification_figures <- function(cl, figs) {
  png(file.path(figs,"balanced_accuracy_comparison.png"),width=1200,height=800,res=140)
  m <- cl$summary$balanced_accuracy; names(m) <- cl$summary$pipeline
  barplot(m[PIPELINES],ylim=c(0,1),las=2,col=c("#4C78A8","#F58518","#54A24B","#E45756"),ylab="Balanced accuracy",main="Repeated grouped out-of-fold performance")
  dev.off()
  classes <- unique(cl$class_specific$population)
  png(file.path(figs,"class_specific_performance.png"),width=1400,height=850,res=140)
  mat <- xtabs(recall_mean ~ population + pipeline, data=cl$class_specific)
  barplot(mat, beside=TRUE, ylim=c(0,1),las=2,col=seq_len(nrow(mat)),ylab="Recall",main="Mean class-specific recall")
  legend("topright",legend=rownames(mat),fill=seq_len(nrow(mat)),bty="n",cex=.8)
  dev.off()
  cm <- cl$confusion
  pooled <- aggregate(n ~ pipeline + population_true + population_predicted,cm,sum)
  png(file.path(figs,"confusion_matrix_panels.png"),width=1400,height=1000,res=140)
  par(mfrow=c(2,2),mar=c(7,7,3,1))
  for(p in PIPELINES){
    z<-pooled[pooled$pipeline==p,]; cls<-sort(unique(c(z$population_true,z$population_predicted)))
    m<-matrix(0,length(cls),length(cls),dimnames=list(cls,cls))
    for(i in seq_len(nrow(z)))m[z$population_true[i],z$population_predicted[i]]<-z$n[i]
    image(seq_along(cls),seq_along(cls),t(m[nrow(m):1,,drop=FALSE]),axes=FALSE,col=grDevices::heat.colors(30),main=p,xlab="Predicted",ylab="Observed")
    axis(1,at=seq_along(cls),labels=cls,las=2,cex.axis=.7);axis(2,at=seq_along(cls),labels=rev(cls),las=2,cex.axis=.7)
  }
  dev.off()
}

write_scientific_report <- function(root, cfg, manifest, qc, class_out, exclusions, calibrated, unit_label) {
  classes <- sort(unique(as.character(manifest[[cfg$population_col]])))
  class_n <- table(factor(as.character(manifest[[cfg$population_col]]),levels=classes))
  score_lines <- apply(class_out$summary,1,function(z) sprintf("- `%s`: mean balanced accuracy %.4f (repeat SD %.4f); mean macro-F1 %.4f.",z[["pipeline"]],as.numeric(z[["balanced_accuracy"]]),as.numeric(z[["balanced_accuracy_sd_across_repetitions"]]),as.numeric(z[["macro_f1"]])))
  comp_lines <- apply(class_out$comparisons,1,function(z) sprintf("- %s, %s: paired effect %.4f (95%% group-bootstrap interval %.4f to %.4f; %s valid bootstrap replicates).",z[["contrast"]],z[["metric"]],as.numeric(z[["paired_effect"]]),as.numeric(z[["ci_lower"]]),as.numeric(z[["ci_upper"]]),z[["bootstrap_valid_replicates"]]))
  content <- c(
    "# Preprocessing experiment report", "",
    "## A. Dataset and processing audit", "",
    sprintf("Eligible specimens retained for analysis: %d. Populations: %s.",nrow(manifest),paste(names(class_n),as.integer(class_n),sep="=",collapse="; ")),
    sprintf("Rows recorded in the exclusion log: %d. Geometry unit: %s.",nrow(exclusions),unit_label),
    if(calibrated) "All eligible rows had a valid calibration in one common physical unit; coordinates were calibrated before geometry calculations." else "Scale-retaining coordinates are in pixels because complete, common-unit calibration was not available; pixel scale is not interpreted as biological otolith size.",
    "The source extraction audit is in `results/audit/audit_report.md`. All four conditions use the same `raw_contours` files (post-component selection/accepted mask repair, pre-feature-smoothing).", "",
    "## B. Preprocessing definitions", "",
    sprintf("Contours were equal-perimeter resampled to %d points. Fixed EFD harmonic count: %d. New smoother: periodic moving average, radius %d, %d pass(es). Shape-only conditions divide by centered RMS radius; retained-scale conditions do not divide by a size statistic.",cfg$point_count,cfg$harmonics,cfg$smoothing_radius,cfg$smoothing_passes),
    "All conditions share deterministic principal-axis orientation and start-point conventions; near-circular and sign-ambiguous cases are flagged. The EFD calculation is the same segment-length-weighted polygon Fourier implementation for every condition.", "",
    "## C. Contour validation", "",
    sprintf("QC rows: %d. Self-intersection was checked on the retained-scale baseline and its smoothed counterpart; uniform rotation, reversal, and scaling do not change crossing topology. No independent manual boundary annotations were supplied, so segmentation accuracy was not estimated.",nrow(qc)),
    "See `results/quality_control/contour_quality_control.csv`, `contour_validation_summary.csv`, and the contour-only overlay PDF. Original-image overlays are not possible unless image files are included in the manifest.", "",
    "## D. Morphometric effects", "",
    "Per-specimen area, perimeter, bounding box, aspect ratio, RMS radius, and pointwise displacement are in `results/quality_control/contour_quality_control.csv`. The scale-only conditions are expected by construction to have RMS radius 1; scale-retaining conditions preserve the observed (calibrated or pixel) RMS radius. This report describes transformations, not biological causation.", "",
    "## E. Geographic classification", "",
    sprintf("Primary model: regularized multinomial logistic regression (`nnet::multinom`, decay=%s); predictors were standardized using training folds only. Requested %d folds and %d repetitions; any fold-count reduction is recorded in `fold_assignments.csv`.",cfg$ridge_decay,cfg$requested_folds,cfg$repetitions),
    "The explicit `group_id` column controlled grouped folds. Fold assignments were shared across the four conditions; all observations lacking a successful contour in any condition were excluded jointly and logged.",
    score_lines,"",
    "## F. Paired statistical comparisons", "",comp_lines,
    "Intervals resample independent groups while preserving paired pipeline predictions. They quantify uncertainty conditional on the fixed repeated-CV out-of-fold predictions; they do not represent variation from retraining across new samples. Repeated-CV variability is separately reported in the metrics table. No conventional t-test over overlapping folds was used.", "",
    "## G. Biological and sampling sensitivity analyses", "",
    "Biological-covariate models and alternative segmentation/point-density sensitivity analyses were not implemented in this run. They require a prespecified scientific model, adequate metadata, and preferably image-level reference masks; no covariate effect is inferred from non-evaluation.", "",
    "## H. Reproducibility", "",
    sprintf("Random seeds: CV %s; bootstrap %s. Configuration: `config/analysis_config.yml`. Package versions and `sessionInfo()` are in `results/reproducibility/`.",cfg$random_seed,cfg$bootstrap_seed),
    "## I. Limitations", "",
    "No independent manual contours or masks are assumed. Image segmentation quality, incomplete pixel calibration, grouping adequacy, class imbalance, repeated fish/otolith linkage, biological confounding, and the finite number of independent groups constrain interpretation. Group-bootstrap intervals are conditional on the fitted predictions. The source's extraction algorithm and its repair choices are held fixed; this experiment cannot attribute effects to alternative thresholding or segmentation.", "",
    "## J. Manuscript-ready results summary", "",
    sprintf("In %d specimens from %d geographic classes with a complete contour in all four preprocessing conditions, we compared fixed-harmonic elliptic Fourier descriptors under two levels of contour smoothing and two levels of global geometric scale treatment using matched repeated grouped cross-validation. The observed estimates and paired intervals are listed above. These results quantify sensitivity of the chosen contour descriptors and predictive performance under the specified sampling design; they do not alone establish biological mechanisms or definitive geographic stock boundaries.",length(unique(manifest[[cfg$specimen_id_col]])),length(classes)),
    ""
  )
  writeLines(unlist(content),file.path(root,cfg$output_dir,"scientific_report.md"))
}

run_experiment <- function(cfg, root, parallel_info = NULL) {
  dirs <- make_dirs(file.path(root, cfg$output_dir))
  if (!is.null(parallel_info)) write_parallel_run_info(file.path(dirs["reproducibility"], "parallel_run_info.csv"), cfg, parallel_info)
  manifest_path <- resolve_path(cfg$input_manifest, root)
  if (!file.exists(manifest_path)) stop("Study manifest not found: ",manifest_path,". No real-data analysis was run; follow the manifest schema in README.md.")
  m <- utils::read.csv(manifest_path,stringsAsFactors=FALSE,check.names=FALSE)
  req <- c(cfg$specimen_id_col,cfg$population_col,cfg$group_id_col,cfg$contour_path_col)
  missing <- setdiff(req,names(m)); if(length(missing)) stop("Manifest missing required columns: ",paste(missing,collapse=", "))
  if(anyNA(m[[cfg$specimen_id_col]])||any(!nzchar(as.character(m[[cfg$specimen_id_col]])))) stop("specimen_id must be non-missing")
  if(anyDuplicated(as.character(m[[cfg$specimen_id_col]]))) stop("specimen_id must be unique; resolve/review duplicates explicitly")
  if(anyNA(m[[cfg$population_col]])||any(!nzchar(as.character(m[[cfg$population_col]])))) stop("population labels must be explicit and non-missing")
  if(anyNA(m[[cfg$group_id_col]])||any(!nzchar(as.character(m[[cfg$group_id_col]])))) stop("group_id must be supplied from actual sampling linkage; it is not inferred")
  m[[cfg$contour_path_col]] <- vapply(as.character(m[[cfg$contour_path_col]]),resolve_path,character(1),root=root)
  m$contour_exists <- file.exists(m[[cfg$contour_path_col]])
  notfound <- which(!m$contour_exists)
  exclusions <- if(length(notfound)) data.frame(specimen_id=m[[cfg$specimen_id_col]][notfound],stage="manifest_ingestion",reason="contour_path_missing",reason_type="technical",stringsAsFactors=FALSE) else data.frame()
  m <- m[m$contour_exists,,drop=FALSE]
  if(!nrow(m)) stop("No manifest contour paths exist; no specimen can be processed")
  # Pilot is a deterministic limit, not an eligibility filter for a production run.
  if(isTRUE(cfg$pilot_mode)){
    set.seed(cfg$random_seed); groups<-split(seq_len(nrow(m)),m[[cfg$population_col]])
    keep<-unlist(lapply(groups,function(ix) sample(ix,min(length(ix),as.integer(cfg$pilot_max_per_population)))))
    m<-m[sort(keep),,drop=FALSE]
  }
  # Use physical calibration only if every current row has finite positive scales and one unit.
  calibrated<-FALSE; unit_label<-"pixels"
  needed_cal<-c(cfg$pixel_size_x_col,cfg$pixel_size_y_col,cfg$calibration_unit_col)
  if(all(needed_cal %in% names(m))){
    px<-suppressWarnings(as.numeric(m[[cfg$pixel_size_x_col]])); py<-suppressWarnings(as.numeric(m[[cfg$pixel_size_y_col]])); units<-unique(as.character(m[[cfg$calibration_unit_col]]))
    calibrated<-all(is.finite(px)&px>0&is.finite(py)&py>0)&length(units)==1L&!is.na(units)&nzchar(units)
    if(calibrated)unit_label<-units[1L]
  }
  if(!calibrated) warning("Incomplete or inconsistent calibration: retaining pixel coordinates for every specimen; do not interpret pixel size as biological size")
  # Duplicate file-content checks are recorded, never used to silently remove rows.
  hashes<-vapply(m[[cfg$contour_path_col]],function(p) unname(tools::md5sum(p)),character(1))
  dup<-which(duplicated(hashes)|duplicated(hashes,fromLast=TRUE))
  duplicate_table<-if(length(dup)) data.frame(specimen_id=m[[cfg$specimen_id_col]][dup],contour_path=m[[cfg$contour_path_col]][dup],content_md5=hashes[dup],status="duplicate_content_review",stringsAsFactors=FALSE) else data.frame(status="no duplicate contour-file content detected",stringsAsFactors=FALSE)
  write_csv(duplicate_table,file.path(dirs["data_quality"],"duplicate_records.csv"))
  # Process common data; a failure in any condition excludes that specimen from every condition.
  out<-build_specimen_results(m,cfg,root,calibrated)
  if(nrow(out$failures)){
    exclusions<-rbind(exclusions,data.frame(specimen_id=out$failures$specimen_id,stage=out$failures$stage,reason=out$failures$reason,reason_type="technical",stringsAsFactors=FALSE))
    failed<-out$failures$specimen_id; m<-m[!m[[cfg$specimen_id_col]]%in%failed,,drop=FALSE]
    out$contours<-out$contours[!out$contours$specimen_id%in%failed,,drop=FALSE]
    out$qc<-out$qc[!out$qc$specimen_id%in%failed,,drop=FALSE]
    out$efd_wide<-out$efd_wide[!out$efd_wide$specimen_id%in%failed,,drop=FALSE]
    out$efd_long<-out$efd_long[!out$efd_long$specimen_id%in%failed,,drop=FALSE]
  }
  if(nrow(exclusions)==0L) exclusions<-data.frame(specimen_id=character(),stage=character(),reason=character(),reason_type=character())
  write_csv(exclusions,file.path(dirs["data_quality"],"exclusion_log.csv"))
  write_csv(out$failures,file.path(dirs["quality_control"],"contour_processing_failures.csv"))
  if(!nrow(m)) stop("No specimen has valid contours in all four conditions; see exclusions/failures")
  # Outputs: long contour coordinates, four per-condition exports, geometry QC, EFDs.
  write_csv(out$contours,file.path(dirs["contours"],"processed_contours_long.csv"))
  for(p in PIPELINES) write_csv(out$contours[out$contours$pipeline==p,,drop=FALSE],file.path(dirs["contours"],paste0(p,".csv")))
  write_csv(out$qc,file.path(dirs["quality_control"],"contour_quality_control.csv"))
  val_summary<-aggregate(cbind(area_change_vs_baseline,perimeter_change_vs_baseline,mean_point_displacement_vs_baseline,max_point_displacement_vs_baseline)~pipeline,data=out$qc,FUN=function(x)c(mean=mean(x,na.rm=TRUE),median=median(x,na.rm=TRUE),q95=unname(quantile(x,.95,na.rm=TRUE))))
  write_csv(val_summary,file.path(dirs["quality_control"],"contour_validation_summary.csv"))
  write_csv(out$efd_long,file.path(dirs["descriptors"],"efd_descriptors_long.csv"))
  write_csv(out$efd_wide,file.path(dirs["descriptors"],"efd_descriptors_wide.csv"))
  write_csv(out$qc[,c("specimen_id","pipeline","n_points","original_rms_radius","achieved_rms_radius","normalized_scale_check","pca_axis_ratio","pca_sign_ambiguous","self_intersection_checked","self_intersection")],file.path(dirs["descriptors"],"efd_descriptor_validation.csv"))
  # Metadata and local inventory outputs are computed only from actual manifest records.
  write_csv(m,file.path(dirs["data_quality"],"master_specimen_metadata.csv"))
  inv<-data.frame(item=c("manifest_rows","contours_available","eligible_after_processing","populations","independent_groups","calibration_status"),
    value=c(nrow(utils::read.csv(manifest_path)),sum(file.exists(m[[cfg$contour_path_col]])),nrow(m),length(unique(m[[cfg$population_col]])),length(unique(m[[cfg$group_id_col]])),if(calibrated)paste0("calibrated ",unit_label) else "pixel coordinates"),stringsAsFactors=FALSE)
  write_csv(inv,file.path(dirs["data_quality"],"dataset_inventory.csv"))
  metadata_fields<-unique(c(req,unlist(cfg$optional_metadata_cols),needed_cal));
  comp<-data.frame(field=metadata_fields,present=metadata_fields%in%names(m),n_nonmissing=vapply(metadata_fields,function(f)if(f%in%names(m))sum(!is.na(m[[f]])&nzchar(as.character(m[[f]]))) else 0L,integer(1)),n_records=nrow(m),stringsAsFactors=FALSE)
  comp$completeness<-comp$n_nonmissing/pmax(comp$n_records,1L)
  write_csv(comp,file.path(dirs["data_quality"],"metadata_completeness.csv"))
  # Classification uses full eligible rows with complete group labels, same folds for all pipelines.
  efd_w<-out$efd_wide
  cls<-run_classification(m,efd_w,cfg,dirs)
  write_csv(cls$predictions,file.path(dirs["classification"],"out_of_fold_predictions.csv"))
  write_csv(cls$folds,file.path(dirs["classification"],"fold_assignments.csv"))
  write_csv(cls$metrics,file.path(dirs["classification"],"classification_metrics_by_pipeline.csv"))
  write_csv(cls$comparisons,file.path(dirs["classification"],"paired_pipeline_comparisons.csv"))
  write_csv(cls$class_specific,file.path(dirs["classification"],"class_specific_performance.csv"))
  write_csv(cls$confusion,file.path(dirs["classification"],"confusion_matrices.csv"))
  write_csv(cls$comparisons,file.path(dirs["classification"],"classification_uncertainty.csv"))
  plot_geometry_qc(out$qc,dirs["figures"])
  write_classification_figures(cls,dirs["figures"])
  if(isTRUE(cfg$write_contour_overlay_pdf)) write_contour_overlay_pdf(out$contours,m,cfg,file.path(dirs["quality_control"],"contour_overlay_examples.pdf"))
  # No source images or manual annotations are assumed.
  writeLines(c("No independent manually traced reference contours or masks were supplied.",
    "Contour overlays compare the baseline and smoothed contour geometry only; original-image overlays require source images.",
    "Review a stratified sample by population and image quality before making biological claims."),file.path(dirs["quality_control"],"manual_validation_plan.md"))
  writeLines(c("Biological-covariate models were not run automatically. Predefine whether they are predictive adjustment or conditional-association analyses, then add verified covariates and use the same group-aware folds.",
    "Alternative segmentation and point-density sensitivity analyses are not part of the primary four-condition factorial design."),file.path(dirs["sensitivity"],"sensitivity_status.md"))
  writeLines(c("Do not interpret a higher single-run balanced accuracy as scientific superiority.",
    "The paired group bootstrap is conditional on fitted OOF predictions; repeated-CV SD is shown separately.",
    "Intervals with fewer than 20 valid bootstrap draws are marked NA."),file.path(dirs["classification"],"statistical_analysis_notes.md"))
  write_scientific_report(root,cfg,m,out$qc,cls,exclusions,calibrated,unit_label)
  invisible(list(manifest=m,results=out,classification=cls))
}
