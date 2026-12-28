PIPELINES <- c("baseline_scale_retained", "smoothed_scale_retained", "shape_only", "smoothed_shape_only")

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
