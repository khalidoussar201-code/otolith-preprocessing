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
    "All four conditions use the same `raw_contours` files (post-component selection/accepted mask repair, pre-feature-smoothing).", "",
    "## B. Preprocessing definitions", "",
    sprintf("Contours were equal-perimeter resampled to %d points. Fixed EFD harmonic count: %d. New smoother: periodic moving average, radius %d, %d pass(es). Shape-only conditions divide by centered RMS radius; retained-scale conditions do not divide by a size statistic.",cfg$point_count,cfg$harmonics,cfg$smoothing_radius,cfg$smoothing_passes),
    "All conditions share deterministic principal-axis orientation and start-point conventions; near-circular and sign-ambiguous cases are flagged. The EFD calculation is the same segment-length-weighted polygon Fourier implementation for every condition.", "",
    "## C. Contour validation", "",
    sprintf("QC rows: %d. Self-intersection was checked on the retained-scale baseline and its smoothed counterpart; uniform rotation, reversal, and scaling do not change crossing topology. No independent manual boundary annotations were supplied, so segmentation accuracy was not estimated.",nrow(qc)),
    "See `quality_control/contour_quality_control.csv`, `contour_validation_summary.csv`, and the contour-only overlay PDF. Original-image overlays are not possible unless image files are included in the manifest.", "",
    "## D. Morphometric effects", "",
    "Per-specimen area, perimeter, bounding box, aspect ratio, RMS radius, and pointwise displacement are in `quality_control/contour_quality_control.csv`. The scale-only conditions are expected by construction to have RMS radius 1; scale-retaining conditions preserve the observed (calibrated or pixel) RMS radius. This report describes transformations, not biological causation.", "",
    "## E. Geographic classification", "",
    sprintf("Primary model: regularized multinomial logistic regression (`nnet::multinom`, decay=%s); predictors were standardized using training folds only. Requested %d folds and %d repetitions; any fold-count reduction is recorded in `fold_assignments.csv`.",cfg$ridge_decay,cfg$requested_folds,cfg$repetitions),
    "The explicit `group_id` column controlled grouped folds. Fold assignments were shared across the four conditions; all observations lacking a successful contour in any condition were excluded jointly and logged.",
    score_lines,"",
    "## F. Paired statistical comparisons", "",comp_lines,
    "Intervals resample independent groups while preserving paired pipeline predictions. They quantify uncertainty conditional on the fixed repeated-CV out-of-fold predictions; they do not represent variation from retraining across new samples. Repeated-CV variability is separately reported in the metrics table. No conventional t-test over overlapping folds was used.", "",
    "## G. Biological and sampling sensitivity analyses", "",
    "Biological-covariate models and alternative segmentation/point-density sensitivity analyses were not implemented in this run. They require a prespecified scientific model, adequate metadata, and preferably image-level reference masks; no covariate effect is inferred from non-evaluation.", "",
    "## H. Reproducibility", "",
    sprintf("Random seeds: CV %s; bootstrap %s. Configuration: `config/analysis_config.yml`. Package versions and `sessionInfo()` are in `reproducibility/`.",cfg$random_seed,cfg$bootstrap_seed),
    "## I. Limitations", "",
    "No independent manual contours or masks are assumed. Image segmentation quality, incomplete pixel calibration, grouping adequacy, class imbalance, repeated fish/otolith linkage, biological confounding, and the finite number of independent groups constrain interpretation. Group-bootstrap intervals are conditional on the fitted predictions. The source's extraction algorithm and its repair choices are held fixed; this experiment cannot attribute effects to alternative thresholding or segmentation.", "",
    "## J. Manuscript-ready results summary", "",
    sprintf("In %d specimens from %d geographic classes with a complete contour in all four preprocessing conditions, we compared fixed-harmonic elliptic Fourier descriptors under two levels of contour smoothing and two levels of global geometric scale treatment using matched repeated grouped cross-validation. The observed estimates and paired intervals are listed above. These results quantify sensitivity of the chosen contour descriptors and predictive performance under the specified sampling design; they do not alone establish biological mechanisms or definitive geographic stock boundaries.",length(unique(manifest[[cfg$specimen_id_col]])),length(classes)),
    ""
  )
  writeLines(unlist(content),file.path(root,cfg$output_dir,"scientific_report.md"))
}
