# Reading benchmark results

**Project authors** · Omar Ben Cherif and Khalid Oussar

The default analysis directory is `results/`. If you change `output_dir`, look under the configured directory for Stage 04 and its optional analyses. The two linkage reports below have separate path settings. Git ignores generated results.

## Trace the analysis population

| Stage | Default file | Question |
| --- | --- | --- |
| 01 | `data_quality/metadata_image_linkage.csv` | Which eligible metadata rows matched an image? |
| 02 | [Extraction diagnostics](../R/extraction/README.md#review-an-extraction-batch) | Which images need inspection or failed? |
| 03 | `data_quality/metadata_contour_linkage.csv` | Which reviewed specimens have a raw contour file? |
| 04 | `data_quality/dataset_inventory.csv` | How many rows, contours, retained specimens, classes and groups remain? Which units apply? |
| 04 | `data_quality/exclusion_log.csv` and `quality_control/contour_processing_failures.csv` | Which specimens failed ingestion or transformation? |

The analysis exclusion log starts at the manifest. Keep the earlier linkage reports and manual exclusions to account for the original sample. Check `data_quality/duplicate_records.csv` for identical contour files before interpreting validation results.

## Read the primary experiment

Start with `scientific_report.md`. For a run with *N* eligible specimens and *R* repetitions, the expected row counts below exclude headers.

| File | Unit of observation |
| --- | --- |
| `quality_control/contour_quality_control.csv` | One specimen and condition, 4 × *N* rows |
| `descriptors/efd_descriptors_wide.csv` | One feature vector per specimen and condition, 4 × *N* rows |
| `classification/fold_assignments.csv` | One held-out fold per specimen and repetition, *N* × *R* rows |
| `classification/out_of_fold_predictions.csv` | One prediction per held-out specimen, condition and repetition, 4 × *N* × *R* rows |
| `classification/classification_metrics_by_pipeline.csv` | One set of scores per condition and repetition |
| `classification/paired_pipeline_comparisons.csv` | One contrast per metric, with point estimate and bootstrap interval |

Within each repetition, verify that all rows with the same `group_id` share a fold. Review `classification/class_specific_performance.csv` and `classification/confusion_matrices.csv` alongside aggregate scores. A paired effect of 0.03 in balanced accuracy means a three-percentage-point gain for the comparison condition. See the [author guide](../docs/author-guide.md) for the interaction and interval definitions.

## Optional analyses

- **Stage 05.** Read `sensitivity/biological_sensitivity_report.md` and `sensitivity/biology_increment_group_bootstrap.csv`. The ablation table appears when individual predictors are omitted in turn.
- **Stage 06.** Compare `smoothing_sensitivity/metrics_summary.csv` with `smoothing_sensitivity/smoothing_geometry_qc.csv`. The file `paired_comparisons_vs_no_smoothing.csv` in the same directory uses zero iterations as the reference within each scale treatment.

## Preserve a run

Archive the analysis directory with the reviewed manifest, extraction settings, source revision and manual decisions. The `reproducibility/` directory contains `processing_parameters.csv`, `session_info.txt`, `package_versions.csv` and `run_log.txt` for the primary run. Review files for identifiers and local paths before sharing. Use a fresh output directory for each new primary run.
