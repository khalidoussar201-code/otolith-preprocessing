# Stage 02 · Extract and review otolith contours

Run this stage from the repository root after [staging the images](../../working/README.md). The extractor expects a bright object on a darker background and one population folder per class under `working/extraction_project/Resources/`.

```sh
Rscript scripts/02_extract_contours.R
```

Install [EBImage](https://bioconductor.org/packages/EBImage/), `future` and `future.apply` first. The [stage script](../../scripts/02_extract_contours.R) supplies the project directory and worker limits to [the module loader](extract_contours.R). It refuses to overwrite a populated extraction tree.

**The benchmark reads `csv/raw_contours/`.** These coordinates come from the selected mask after any accepted mask repair. The extractor's optional smoothing and normalization produce separate exports. The benchmark applies its own four transformations to the same raw coordinates.

## How the boundary is selected

1. [Thresholding](thresholding.R) builds global masks and a blurred estimate of the main bright object. A local threshold can supply additional candidates when confidence is low.
2. [Component screening](component_screening.R) evaluates size, edge contact and object support. The default candidate area range spans 0.1% to 45% of image area.
3. [Contour diagnostics](contour_diagnostics.R) assess jumps, radial spikes, shape and self-intersections. [Mask repair](mask_repair.R) can fill enclosed holes under area-change constraints.
4. [Image processing](process_image.R) selects the boundary, assigns review flags and writes outputs. [Contour smoothing](contour_smoothing.R) checks geometric change and landmark retention for the separate selected export.
5. [Batch processing](run_batch.R) combines image records and saves the effective settings.

See [settings.R](settings.R) for thresholds, orientation, preview policy and optional watershed splitting. Keep `save_raw_contours = TRUE` for Stage 03. Record any changes with the run. Use `parallel_workers` in the [project configuration](../../config/analysis_config.yml) to limit memory use.

## Review an extraction batch

Open `working/extraction_project/Results/Contours/_batch_metadata/`.

| File | Review task |
| --- | --- |
| `run_manifest.csv` | Check the number of images, status counts, runtime and worker settings. |
| `effective_configuration.csv` | Preserve the settings alongside the batch. |
| `batch_extraction_diagnostics.csv` | Locate low-confidence cases, flags and processing errors. |
| `calibration_template.csv` | Record manual labels and defects. Physical pixel sizes belong in the specimen metadata. |

Each population folder under `Results/Contours/` uses the original image stem for its files.

| Folder | Contents |
| --- | --- |
| `csv/raw_contours/` | The benchmark input, with image-space `x` and `y` coordinates |
| `csv/selected_contours/` and `csv/normalized_contours/` | Separate processed and normalized outlines |
| `csv/candidate_summaries/` and `csv/diagnostics/` | Candidate scores and per-image quality records |
| `png/normalized_contour_previews/` | Image and normalized outline panels for successfully processed images by default |
| `png/qc_previews/` and `png/selected_masks/` | Additional inspection images for flagged cases by default |
| `csv/elliptic_fourier_descriptors/` | Optional [Momocs](https://rdrr.io/cran/Momocs/man/efourier.html) export when available. Stage 04 computes descriptors independently. |

Inspect every `review` image and a sample of `accepted` images from each class. Look for clipped edges, debris, missing lobes and merged objects. For `rejected` records, read the error and check whether any partial files remain. Stage 03 uses file existence, so reconcile the reviewed rows in `working/manifest_review.csv` before continuing.

## Troubleshooting

- **No images found.** Check the Stage 01 linkage report and the immediate population subfolders of `Resources/`. The extractor does not search deeper levels.
- **Many flagged images.** Inspect image polarity, framing, focus and scale before changing thresholds. Compare candidate masks with the original images and document decisions across classes.
- **Memory pressure.** Reduce `parallel_workers` to one and retry in a fresh extraction directory after archiving the previous batch.
- **No optional Fourier files.** Check `compute_efd` and the availability of Momocs. Missing optional files do not prevent the primary experiment.

## Provenance

This directory contains the modular version of the v4.2.2 parallel extractor by Omar Ben Cherif and Khalid Oussar, distributed under its [MIT license](LICENSE). The original source is available at Git revision `d263690` under `otolith-preprocessing-benchmark/source_audit/repository/contour_extraction.R`. The [module test](../../tests/test_extraction_modules.R) checks loading and geometry without opening images. Validate segmentation separately on representative specimens.

See the [benchmark references](../../README.md#references) for data and methods.
