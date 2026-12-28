# Author guide

Start with [the benchmark runner](../R/run_benchmark.R). It reads a reviewed manifest, determines the coordinate units, computes the four representations of each outline, excludes incomplete specimens across all conditions and evaluates the remaining specimens on shared folds.

## Find the method behind a result

| Research question | Implementation | Evidence to inspect under the output directory |
| --- | --- | --- |
| Which specimens entered the experiment? | [Input preparation](../R/inputs/prepare_inputs.R), [manifest assembly](../R/inputs/build_manifest.R) | `data_quality/master_specimen_metadata.csv` and `data_quality/exclusion_log.csv` |
| How was the image segmented? | [Extraction settings](../R/extraction/settings.R), [single-image workflow](../R/extraction/process_image.R) | Review the separate extraction batch under `working/extraction_project/Results/Contours/` |
| Were physical units available? | [Calibration decision](../R/inputs/manifest.R) | `data_quality/dataset_inventory.csv` |
| How did smoothing and scale change the contour? | [Alignment and preprocessing](../R/contours/preprocess.R), [geometry](../R/contours/geometry.R) | `quality_control/contour_quality_control.csv` |
| How were features calculated? | [Fourier descriptors](../R/contours/fourier_descriptors.R), [feature assembly](../R/contours/build_features.R) | `descriptors/efd_descriptors_wide.csv` |
| Which specimens were held out together? | [Grouped folds](../R/validation/grouped_folds.R), [cross-validation](../R/validation/cross_validation.R) | `classification/fold_assignments.csv` |
| How were scores and intervals calculated? | [Classifier](../R/validation/multinomial_model.R), [metrics](../R/validation/metrics.R), [paired bootstrap](../R/validation/compare_conditions.R) | `classification/paired_pipeline_comparisons.csv` |
| Did biological variables improve prediction? | [Encoding](../R/biology/encode_covariates.R), [model comparisons](../R/biology/compare_models.R) | `sensitivity/biology_increment_group_bootstrap.csv` |
| Did stronger smoothing help? | [Iteration grid](../R/smoothing/build_features.R), [paired comparisons](../R/smoothing/compare_iterations.R) | `smoothing_sensitivity/paired_comparisons_vs_no_smoothing.csv` |

## Read and change the code

[The loader](../R/load_benchmark.R) lists the benchmark modules explicitly. The extractor runs in its own environment because its geometry functions use different conventions. Keep stage scripts small and add reusable functions to the relevant module.

For an interactive check, open the root RStudio project and run the following code. The synthetic test writes only to the R session's temporary directory.

```r
source("R/load_benchmark.R")
cfg <- yaml::read_yaml("config/analysis_config.yml")
checks <- run_synthetic_tests(cfg, tempdir())
stopifnot(all(checks$passed))
```

Run the [end-to-end example](../tests/test_end_to_end.R) after changing a transformation, fold rule or output schema. The [extractor test](../tests/test_extraction_modules.R) checks module loading and a geometry calculation. Review segmentation on representative images before interpreting a study run.

## Prepare a manuscript

Record the Git revision, settings, grouping unit, class counts, exclusions and coordinate units. Keep the run's `reproducibility/` directory with the tables. Report the paired contrasts and identify the held-out unit. The intervals condition on saved predictions. Choosing the best smoothing level on the same predictions requires a separate validation study before claiming an optimum.

## Moving from the nested project

The repository root now contains the RStudio project. Keep original images and metadata in the same relative locations under `input/`. Preserve the old working directory and results when migrating an existing study. Review saved absolute paths before reusing manifests. The numbered stage commands are listed in the [README](../README.md#run-the-benchmark).
