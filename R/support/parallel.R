# Project authors: Omar Ben Cherif and Khalid Oussar

# Shared parallel configuration and live progress helpers.
# Windows-safe: future::multisession uses separate R sessions.

parallel_worker_count <- function(cfg) {
  requested <- suppressWarnings(as.integer(cfg$parallel_workers %||% 8L))
  if (!is.finite(requested) || requested < 1L) {
    requested <- 1L
  }
  detected <- parallel::detectCores(logical = TRUE)
  if (is.na(detected) || detected < 1L) {
    detected <- 1L
  }
  reserve <- suppressWarnings(as.integer(
    cfg$parallel_reserve_logical_cores %||% 0L
  ))
  if (!is.finite(reserve) || reserve < 0L) {
    reserve <- 0L
  }
  available <- max(1L, as.integer(detected) - reserve)
  if (requireNamespace("parallelly", quietly = TRUE)) {
    available <- min(available, parallelly::availableCores())
  }
  actual <- min(requested, available)
  list(
    requested = requested,
    detected_logical = as.integer(detected),
    reserved_logical = reserve,
    used = actual
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

setup_parallel_backend <- function(cfg, label = "pipeline") {
  if (
    !requireNamespace("future", quietly = TRUE) ||
      !requireNamespace("future.apply", quietly = TRUE)
  ) {
    warning("Parallel packages unavailable; running sequentially.")
    return(list(
      requested = 1L,
      detected_logical = parallel::detectCores(logical = TRUE),
      reserved_logical = 0L,
      used = 1L,
      backend = "sequential"
    ))
  }
  info <- parallel_worker_count(cfg)
  backend <- if (info$used > 1L) "future::multisession" else "sequential"
  if (info$used > 1L) {
    future::plan(future::multisession, workers = info$used)
  } else {
    future::plan(future::sequential)
  }
  message(sprintf(
    "[%s] parallel backend=%s; requested=%d, detected logical cores=%d, reserved=%d, workers used=%d",
    label,
    backend,
    info$requested,
    info$detected_logical,
    info$reserved_logical,
    info$used
  ))
  c(info, list(backend = backend))
}

reset_parallel_backend <- function() {
  if (requireNamespace("future", quietly = TRUE)) {
    future::plan(future::sequential)
  }
  invisible(TRUE)
}

progress_tracker <- function(total, label = "task", interval_seconds = 5) {
  started <- Sys.time()
  last <- started
  done <- 0L
  tick <- function(n = 1L, force = FALSE, detail = "") {
    done <<- done + as.integer(n)
    now <- Sys.time()
    if (
      force ||
        done >= total ||
        as.numeric(difftime(now, last, units = "secs")) >= interval_seconds
    ) {
      elapsed <- as.numeric(difftime(now, started, units = "secs"))
      rate <- if (elapsed > 0) done / elapsed else NA_real_
      eta <- if (is.finite(rate) && rate > 0) {
        (total - done) / rate
      } else {
        NA_real_
      }
      message(sprintf(
        "[%s] %d/%d (%.1f%%), elapsed %.1fs, rate %.2f/s, ETA %.1fs%s",
        label,
        done,
        total,
        100 * done / max(total, 1L),
        elapsed,
        rate,
        eta,
        if (nzchar(detail)) paste0("; ", detail) else ""
      ))
      last <<- now
    }
    invisible(done)
  }
  list(tick = tick, finish = function(detail = "completed") {
    tick(0L, TRUE, detail)
  })
}

write_parallel_run_info <- function(path, cfg, info) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  out <- data.frame(
    parameter = c(
      "backend",
      "requested_workers",
      "detected_logical_cores",
      "reserved_logical_cores",
      "workers_used"
    ),
    value = c(
      info$backend,
      info$requested,
      info$detected_logical,
      info$reserved_logical,
      info$used
    ),
    stringsAsFactors = FALSE
  )
  utils::write.csv(out, path, row.names = FALSE)
}
