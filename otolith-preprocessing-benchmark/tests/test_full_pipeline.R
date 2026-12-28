# End-to-end software integration test. All generated specimens are synthetic and
# kept in tempdir(); no synthetic outputs are written to the study-results folder.
args <- commandArgs(trailingOnly = FALSE)
f <- grep("^--file=", args, value = TRUE)
if (!length(f)) stop("Run with Rscript tests/test_full_pipeline.R from the project folder")
script_path <- normalizePath(sub("^--file=", "", f[1L]), mustWork = TRUE)
root <- dirname(dirname(script_path))
options(error = function() { traceback(20L); q(status = 1L) })
source(file.path(root, "R", "otolith_pipeline.R"))
cfg <- yaml::read_yaml(file.path(root, "config", "analysis_config.yml"))
tmp <- tempfile("otolith-synthetic-integration-")
dir.create(tmp, recursive = TRUE)
dir.create(file.path(tmp, "input", "contours"), recursive = TRUE)
set.seed(501)
labels <- c("A", "B", "C")
rows <- list()
for (cl in seq_along(labels)) for (i in seq_len(10L)) {
  n <- 360L
  theta <- seq(0, 2*pi, length.out=n+1L)[-(n+1L)]
  rr <- switch(cl,
    1L, 1 + .08*cos(3*theta) + .025*sin(6*theta),
    2L, 1 + .10*cos(4*theta+.2) + .02*sin(7*theta),
    3L, 1 + .11*sin(5*theta) + .02*cos(8*theta))
  xy <- cbind((1.7 + runif(1,-.1,.1))*rr*cos(theta), (1.1+runif(1,-.1,.1))*rr*sin(theta))
  ang <- runif(1,-pi,pi)
  rot <- matrix(c(cos(ang),-sin(ang),sin(ang),cos(ang)),2L,byrow=TRUE)
  xy <- sweep(xy %*% rot,2L,c(runif(1,-10,10),runif(1,-5,5)),"+")
  shift <- sample.int(n,1L)-1L
  ix <- c(seq.int(shift+1L,n),if(shift)seq_len(shift) else integer())
  xy <- xy[ix,,drop=FALSE]
  id <- sprintf("S%02d",(cl-1L)*10L+i)
  path <- file.path(tmp,"input","contours",paste0(id,".csv"))
  utils::write.csv(data.frame(x=xy[,1],y=xy[,2]),path,row.names=FALSE)
  rows[[length(rows)+1L]] <- data.frame(specimen_id=id,population=labels[cl],group_id=paste0("fish_",id),
                                        contour_path=file.path("input","contours",paste0(id,".csv")),stringsAsFactors=FALSE)
}
utils::write.csv(do.call(rbind,rows),file.path(tmp,"input","manifest.csv"),row.names=FALSE)
cfg$input_manifest <- "input/manifest.csv"
cfg$output_dir <- "test_results"
cfg$point_count <- 128L
cfg$harmonics <- 10L
cfg$requested_folds <- 3L
cfg$repetitions <- 2L
cfg$bootstrap_replicates <- 30L
cfg$max_iterations <- 500L
cfg$write_contour_overlay_pdf <- TRUE
res <- run_experiment(cfg,tmp)
stopifnot(nrow(res$results$qc)==30L*4L)
stopifnot(nrow(res$results$efd_wide)==30L*4L)
stopifnot(nrow(res$classification$predictions)==30L*4L*2L)
stopifnot(all(res$results$qc$normalized_scale_check[!is.na(res$results$qc$normalized_scale_check)]<1e-9))
need <- c("results/quality_control/contour_quality_control.csv",
          "results/descriptors/efd_descriptors_long.csv",
          "results/classification/fold_assignments.csv",
          "results/classification/out_of_fold_predictions.csv",
          "results/classification/paired_pipeline_comparisons.csv",
          "results/quality_control/contour_overlay_examples.pdf",
          "test_results/scientific_report.md")
# Actual output_dir for this test is test_results; replace the normal result paths.
need <- file.path(tmp, sub("^results/", "test_results/", need))
stopifnot(all(file.exists(need)))
stopifnot(length(unique(res$classification$folds$specimen_id))==30L)
unlink(tmp, recursive = TRUE)
cat("PASS: synthetic end-to-end pipeline created all four conditions, descriptors, grouped folds, predictions, paired comparisons, and report; temporary fixture removed on exit.\n")
