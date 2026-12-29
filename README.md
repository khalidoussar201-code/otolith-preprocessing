# Otolith Preprocessing Benchmark

[![R benchmark tests](https://github.com/khalidoussar201-code/otholit-preprocising/actions/workflows/r-tests.yml/badge.svg)](https://github.com/khalidoussar201-code/otholit-preprocising/actions/workflows/r-tests.yml)
[![R 4.1 or newer](https://img.shields.io/badge/R-4.1%2B-276DC3)](#installation)
[![MIT license](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**Authors** · Omar Ben Cherif and Khalid Oussar

**How much do contour smoothing and scale removal change otolith classification?** This R workflow compares four representations of each otolith using the same specimens, Fourier resolution, classifier and held-out groups.

| Contour treatment | Scale retained | Unit RMS radius |
| --- | --- | --- |
| No additional smoothing | `baseline_scale_retained` | `shape_only` |
| One moving-average pass | `smoothed_scale_retained` | `smoothed_shape_only` |

The benchmark reports paired changes in balanced accuracy and macro-F1, class recall, confusion matrices and contour displacement. Optional analyses assess biological covariates and smoothing intensity. The repository includes synthetic tests. Study images, private metadata and original study results are excluded.

**Contents** · [Quick start](#quick-start) · [Installation](#installation) · [Workflow](#workflow) · [Configuration](#configuration) · [Results](#results) · [Troubleshooting](#troubleshooting) · [Citation](#citation) · [References](#references)

## Quick start

From the repository root, install the analysis packages and run the synthetic example. These shell commands require Rscript on your path.

```sh
Rscript -e 'install.packages(c("yaml", "nnet", "future", "future.apply"), repos = "https://cloud.r-project.org")'
Rscript scripts/00_run_checks.R
Rscript tests/test_end_to_end.R
```

The first check tests transformations and biological encoding. The integration test creates 30 artificial contours, compares sequential and parallel predictions when available, runs a smoothing comparison and exercises a separate two-class example. Look for `PASS` messages. A warning about inconsistent calibration is expected for the mixed-unit fixture. The integration test removes its temporary study outputs.

## Installation

Use R 4.1 or later for the analysis. Open [the RStudio project](otolith-preprocessing-benchmark.Rproj) or run commands from the directory containing this README.

**Image extraction.** In addition to the quick-start packages, install EBImage from Bioconductor in an R session.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("EBImage")
```

**Pinned environment.** The [lockfile](renv.lock) targets R 4.6.2 and Bioconductor 3.24. To use an isolated project library, run these commands in R from the repository root. A source installation may need system development libraries for FFTW, curl and image formats.

```r
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::restore()
renv::load()
```

When using this library, run `renv::load()` in each fresh R session and execute stages with `source("scripts/00_run_checks.R")` or the corresponding path below. A separate shell invocation of Rscript starts a new session.

## Workflow

```mermaid
flowchart TD
    A["01 · Match images and metadata"] --> B["02 · Extract contours"]
    B --> C["Review boundaries and confirm independent groups"]
    C --> D["03 · Build the analysis manifest"]
    D --> E["04 · Compare four conditions on shared folds"]
    E --> F["Paired effects and scientific report"]
    E --> G["05 · Biological covariates"]
    E --> H["06 · Smoothing intensity"]
```

Place [images](input/images/README.md) under `input/images/` and [semicolon-delimited metadata](input/metadata/zones/README.md) under `input/metadata/zones/`. The default expects two populations and a bright otolith on a darker background. Check the example tables before importing your data.

| Stage | Script | Decision or output |
| --- | --- | --- |
| 00 | [Run checks](scripts/00_run_checks.R) | Confirm the synthetic checks pass. |
| 01 | [Prepare inputs](scripts/01_prepare_inputs.R) | Check image matches. Copy verified grouping values into `working/manifest_review.csv`. |
| 02 | [Extract contours](scripts/02_extract_contours.R) | Inspect [diagnostics and previews](R/extraction/README.md). Record exclusions before proceeding. |
| 03 | [Build manifest](scripts/03_build_analysis_manifest.R) | Reconcile missing contours and verify `input/manifest.csv`. |
| 04 | [Run benchmark](scripts/04_run_benchmark.R) | Fit the four conditions and inspect the report and saved folds. |
| 05 | [Assess biology](scripts/05_assess_biological_covariates.R) | Optional comparison of descriptors alone against descriptors plus verified covariates. |
| 06 | [Assess smoothing](scripts/06_assess_smoothing.R) | Optional comparison of 0, 100, 150, 200, 400 and 700 weighted smoothing iterations. |

Stages 05 and 06 each depend on Stage 04 and can run independently. Keep the manifest, calibration, folds and output directory together. See the [working-directory guide](working/README.md) before repeating a stage.

## Configuration

Edit [analysis_config.yml](config/analysis_config.yml) for study-specific paths, field mappings and model settings. [Extraction settings](R/extraction/settings.R) control segmentation separately.

| Setting | Default | Interpretation |
| --- | --- | --- |
| `expected_zone_count` | 2 | Number of classes after excluding labels matching `other` or `unknown` |
| `point_count`, `harmonics` | 256, 20 | Equally spaced contour points and 80 Fourier coefficients |
| `smoothing_radius`, `smoothing_passes` | 1, 1 | One equal-weight average over a point and its two neighbours |
| `requested_folds`, `repetitions` | 10, 5 | Grouped cross-validation, limited by available independent groups |
| `ridge_decay` | 0.01 | Regularization for multinomial logistic regression |
| `bootstrap_replicates` | 1,000 | Requested paired group resamples |
| `parallel_workers` | 8 | Requested worker limit for extraction and primary classification |

The shape-only implementation divides by the root-mean-square radius. The `scale_statistic` field records this convention. See [the methods guide](docs/author-guide.md) for equations, validation design and interpretation.

## Results

Start with `results/scientific_report.md` and the [results dictionary](results/README.md). Verify sample counts, physical units and grouping before comparing scores. A completed primary run is protected by the presence of its report. Set `output_dir` to a fresh location such as `results/run-02` for a new experiment.

- **Grouping determines the prediction target.** Holding out fish and holding out hauls answer different questions.
- **Scale requires calibration.** Differences in magnification can affect pixel-based predictions. Check the inventory before attributing a difference to biological size.
- **Sensitivity analyses are exploratory.** Added covariates measure predictive association. Validate any chosen smoothing level on independent data or through nested evaluation.

## Troubleshooting

| Symptom | First check |
| --- | --- |
| Missing image matches | Compare filename stems, duplicate IDs and leading zeros with the linkage report. |
| Missing `group_id` | Stage 01 intentionally leaves the review field blank. Verify `fish_reference_candidate` against sampling records. |
| Grouped folds cannot be constructed | Count distinct groups per class and inspect the sampling design. Never split related images to increase fold count. |
| Stage 06 rejects saved folds | Compare the manifest with the eligible Stage 04 IDs and groups. Pilot sampling or processing exclusions can change the set. |
| Memory pressure | Set `parallel_workers` to 1 and review the [extraction guide](R/extraction/README.md#troubleshooting). |

## Citation

Use [CITATION.cff](CITATION.cff) for software attribution. Include the exact release or commit used. The citation metadata for this repository lists the following software reference.

> Ben Cherif, O., & Oussar, K. (2026). *Otolith Preprocessing Benchmark* (Version 0.1.0) [Computer software]. [GitHub repository](https://github.com/khalidoussar201-code/otholit-preprocising).

Cite the dataset actually used in your analysis separately. The motivating dataset is listed below. Check its source record for terms of use.

## References

- Campana, S. E., & Casselman, J. M. (1993). [Stock discrimination using otolith shape analysis](https://doi.org/10.1139/f93-123). *Canadian Journal of Fisheries and Aquatic Sciences, 50*(5), 1062–1083.
- Kuhl, F. P., & Giardina, C. R. (1982). [Elliptic Fourier features of a closed contour](https://doi.org/10.1016/0146-664X%2882%2990034-X). *Computer Graphics and Image Processing, 18*(3), 236–258.
- Libungan, L. A., & Pálsson, S. (2015). [ShapeR: An R package to study otolith shape variation among fish populations](https://doi.org/10.1371/journal.pone.0121102). *PLOS ONE, 10*(3), e0121102.
- Andrialovanirina, N., Hache, A., Mahe, K., Couette, S., & Poisson Caillault, E. (2022). [Data applied to automatic method to transform routine otolith images for a standardized otolith database using R](https://doi.org/10.17882/91023). SEANOE [Data set].

## License and contributions

The [benchmark](LICENSE) and [extractor](R/extraction/LICENSE) carry MIT licenses. See [contribution guidelines](CONTRIBUTING.md) for tests and [the release checklist](docs/release-checklist.md) for publication review.
