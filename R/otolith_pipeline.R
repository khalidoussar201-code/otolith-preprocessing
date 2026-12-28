# Core functions for the reproducible otolith preprocessing experiment.
# Resolve relative to this file even when a script is sourced outside the project.
.pipeline_dir <- local({
  files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  dirname(normalizePath(tail(files[basename(files) == "otolith_pipeline.R"], 1L), mustWork = TRUE))
})
for (.module in c("parallel_helpers", "contour_geometry", "fourier_descriptors",
                  "classification", "reporting")) {
  source(file.path(.pipeline_dir, paste0(.module, ".R")), local = TRUE)
}
rm(.module, .pipeline_dir)

PIPELINES <- c("baseline_scale_retained", "smoothed_scale_retained", "shape_only", "smoothed_shape_only")

ensure_dir <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")

resolve_path <- function(x, root) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", x)) x else file.path(root, x)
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
  pkgs <- intersect(c("yaml", "nnet", "future", "future.apply", "EBImage"), rownames(installed.packages()))
  pv <- data.frame(package = pkgs, version = vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1)), stringsAsFactors = FALSE)
  write_csv(pv, file.path(out_dir, "package_versions.csv"))
  params <- data.frame(parameter = names(cfg), value = vapply(cfg, function(x) paste(unlist(x), collapse = ";"), character(1)), stringsAsFactors = FALSE)
  write_csv(params, file.path(out_dir, "processing_parameters.csv"))
  writeLines(log_lines, file.path(out_dir, "run_log.txt"))
}

read_manifest <- function(path, cfg) {
  m <- utils::read.csv(path, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"))
  if (cfg$group_id_col %in% names(m)) m[[cfg$group_id_col]] <- trimws(m[[cfg$group_id_col]])
  m
}

manifest_calibration <- function(m, cfg) {
  cols <- c(cfg$pixel_size_x_col, cfg$pixel_size_y_col, cfg$calibration_unit_col)
  pixels <- list(enabled = FALSE, unit = "pixels")
  if (!nrow(m) || length(cols) != 3L || !all(cols %in% names(m))) return(pixels)
  units <- unique(trimws(as.character(m[[cols[3L]]])))
  if (length(units) != 1L || is.na(units) || !nzchar(units)) return(pixels)
  for (col in cols[1:2]) {
    sizes <- suppressWarnings(as.numeric(m[[col]]))
    if (any(!is.finite(sizes) | sizes <= 0)) return(pixels)
  }
  list(enabled = TRUE, unit = units)
}

read_specimen_xy <- function(manifest, i, cfg, calibrated) {
  xy <- read_xy(manifest[[cfg$contour_path_col]][i])
  if (calibrated) {
    xy[, 1L] <- xy[, 1L] * as.numeric(manifest[[cfg$pixel_size_x_col]][i])
    xy[, 2L] <- xy[, 2L] * as.numeric(manifest[[cfg$pixel_size_y_col]][i])
  }
  xy
}

build_specimen_results <- function(manifest, cfg, root, calibrated) {
  ids <- as.character(manifest[[cfg$specimen_id_col]])
  all_contours <- list(); qc <- list(); efd_w <- list(); efd_l <- list(); failures <- list()
  tracker <- progress_tracker(length(ids), "contour/features", as.numeric(cfg$progress_interval_seconds %||% 5))
  for (i in seq_len(nrow(manifest))) {
    id <- ids[i]
    tryCatch({
      raw <- read_specimen_xy(manifest, i, cfg, calibrated)
      conditions <- lapply(PIPELINES, function(nm) prepare_condition(raw,
        nm %in% c("smoothed_scale_retained", "smoothed_shape_only"),
        nm %in% c("shape_only", "smoothed_shape_only"), cfg))
      names(conditions) <- PIPELINES
      base <- conditions[[PIPELINES[1L]]]$xy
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

run_experiment <- function(cfg, root, parallel_info = NULL) {
  dirs <- make_dirs(file.path(root, cfg$output_dir))
  if (!is.null(parallel_info)) write_parallel_run_info(file.path(dirs["reproducibility"], "parallel_run_info.csv"), cfg, parallel_info)
  manifest_path <- resolve_path(cfg$input_manifest, root)
  if (!file.exists(manifest_path)) stop("Study manifest not found: ",manifest_path,". No real-data analysis was run; follow the manifest schema in README.md.")
  m <- read_manifest(manifest_path, cfg)
  manifest_count <- nrow(m)
  req <- c(cfg$specimen_id_col,cfg$population_col,cfg$group_id_col,cfg$contour_path_col)
  missing <- setdiff(req,names(m)); if(length(missing)) stop("Manifest missing required columns: ",paste(missing,collapse=", "))
  if(anyNA(m[[cfg$specimen_id_col]])||any(!nzchar(as.character(m[[cfg$specimen_id_col]])))) stop("specimen_id must be non-missing")
  if(anyDuplicated(tolower(m[[cfg$specimen_id_col]]))) stop("specimen_id must be unique; resolve/review duplicates explicitly")
  if(anyNA(m[[cfg$population_col]])||any(!nzchar(as.character(m[[cfg$population_col]])))) stop("population labels must be explicit and non-missing")
  if(anyNA(m[[cfg$group_id_col]])||any(!nzchar(as.character(m[[cfg$group_id_col]])))) stop("group_id must be supplied from actual sampling linkage; it is not inferred")
  m[[cfg$contour_path_col]] <- vapply(as.character(m[[cfg$contour_path_col]]),resolve_path,character(1),root=root)
  m$contour_exists <- file.exists(m[[cfg$contour_path_col]])
  available_count <- sum(m$contour_exists)
  notfound <- which(!m$contour_exists)
  exclusions <- if(length(notfound)) data.frame(specimen_id=m[[cfg$specimen_id_col]][notfound],stage="manifest_ingestion",reason="contour_path_missing",reason_type="technical",stringsAsFactors=FALSE) else data.frame()
  m <- m[m$contour_exists,,drop=FALSE]
  if(!nrow(m)) stop("No manifest contour paths exist; no specimen can be processed")
  # Pilot is a deterministic limit, not an eligibility filter for a production run.
  if(isTRUE(cfg$pilot_mode)){
    set.seed(cfg$random_seed); groups<-split(seq_len(nrow(m)),m[[cfg$population_col]])
    keep<-unlist(lapply(groups,function(ix) ix[sample.int(length(ix), min(length(ix), as.integer(cfg$pilot_max_per_population)))]))
    m<-m[sort(keep),,drop=FALSE]
  }
  # Use physical calibration only if every current row has finite positive scales and one unit.
  needed_cal <- c(cfg$pixel_size_x_col, cfg$pixel_size_y_col, cfg$calibration_unit_col)
  calibration <- manifest_calibration(m, cfg)
  calibrated <- calibration$enabled
  unit_label <- calibration$unit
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
    value=c(manifest_count,available_count,nrow(m),length(unique(m[[cfg$population_col]])),length(unique(m[[cfg$group_id_col]])),if(calibrated)paste0("calibrated ",unit_label) else "pixel coordinates"),stringsAsFactors=FALSE)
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
