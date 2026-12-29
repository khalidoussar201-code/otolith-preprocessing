# Project authors: Omar Ben Cherif and Khalid Oussar

write_runtime_info <- function(out_dir, cfg, log_lines) {
  ensure_dir(out_dir)
  writeLines(
    capture.output(utils::sessionInfo()),
    file.path(out_dir, "session_info.txt")
  )
  pkgs <- intersect(
    c("yaml", "nnet", "future", "future.apply", "EBImage"),
    rownames(installed.packages())
  )
  pv <- data.frame(
    package = pkgs,
    version = vapply(
      pkgs,
      function(p) as.character(utils::packageVersion(p)),
      character(1)
    ),
    stringsAsFactors = FALSE
  )
  write_csv(pv, file.path(out_dir, "package_versions.csv"))
  params <- data.frame(
    parameter = names(cfg),
    value = vapply(
      cfg,
      function(x) paste(unlist(x), collapse = ";"),
      character(1)
    ),
    stringsAsFactors = FALSE
  )
  write_csv(params, file.path(out_dir, "processing_parameters.csv"))
  writeLines(log_lines, file.path(out_dir, "run_log.txt"))
}
