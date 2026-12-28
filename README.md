# Otolith Preprocessing Benchmark

A reproducible R pipeline for testing how image and contour preprocessing choices affect morphometric classification. The workflow is designed for otolith studies, but the contour-analysis core can be adapted to other biological objects represented by closed two-dimensional outlines.

The central question is:

> Does a preprocessing choice change the classification result when the specimens, classifier, validation folds, and descriptor settings are held constant?

The repository compares four primary representations:

1. raw contour with scale retained;
2. one-pass smoothed contour with scale retained;
3. raw contour with global scale removed;
4. one-pass smoothed contour with global scale removed.

It also provides a separate smoothing-intensity sensitivity analysis using 0, 100, 150, 200, 400, and 700 weighted three-point iterations. The pipeline reports balanced accuracy, macro-F1, class-specific recall, confusion matrices, paired out-of-fold comparisons, contour displacement, and optional biological-covariate contributions.

## What this repository does

- stages images and metadata without modifying original files;
- matches image identifiers to metadata and records linkage failures;
- extracts contours using the audited parallel contour extractor;
- performs topology and contour-quality checks;
- canonicalizes, resamples, smooths, and optionally scale-normalizes contours;
- calculates elliptic Fourier descriptors;
- evaluates matched preprocessing conditions using grouped repeated cross-validation;
- quantifies how smoothing changes contour geometry and classification;
- optionally evaluates age, size, sex, maturity, and sampling-year covariates;
- records configuration, package versions, worker settings, and run metadata.

The repository does **not** contain the plaice images, private metadata, manuscript figures, study-specific balanced-zone files, or generated results from the original analysis.

## Start here

Run commands from the repository root. After installing the [dependencies](#requirements), try the synthetic example without study images or metadata.

```sh
Rscript scripts/00_run_checks.R
Rscript tests/test_end_to_end.R
```

The example generates temporary outlines, runs the four conditions and checks the resulting predictions. For your own data, follow the [input contract](#input-contract) and [numbered stages](#run-the-benchmark).

## Repository structure

| Location | Purpose |
| --- | --- |
| [scripts](scripts/) | Numbered commands for preparing inputs, running the benchmark and testing sensitivity |
| [config/analysis_config.yml](config/analysis_config.yml) | Input fields, preprocessing settings, folds, seeds and workers |
| [R](R/) | Analysis functions organized by research task |
| [tests](tests/) | Synthetic fixtures and regression tests |
| [input](input/) | Local images, metadata and the reviewed manifest |
| [working](working/) | Staged copies, review files and extracted contours |
| [results](results/) | Tables, figures, diagnostics and reproducibility records |

The [author guide](docs/author-guide.md) maps each research question to its implementation, tests and output files. See the [release checklist](docs/release-checklist.md) before publishing a version.

## Requirements

Use R 4.1 or newer. The validated development environment used R 4.6.0 on Windows 11. Install the required packages once:

```r
install.packages(c("yaml", "nnet", "future", "future.apply"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("EBImage")
```

For a pinned environment, open the project folder with R 4.6.2 and restore the project library from `renv.lock` (Bioconductor 3.24). The full restore includes EBImage and may require system libraries for FFTW, curl and image formats.

```r
install.packages("renv")
renv::restore()
renv::load()
```

Run `renv::load()` again in each fresh session when using that library. The synthetic tests only require yaml, nnet, future and future.apply with their dependencies.

Extraction and primary cross-validation request up to eight workers by default. Set `parallel_workers` to 1 for sequential execution. The primary classifier runs folds in parallel within each repetition and shares the fold assignments across conditions. Corrected fold balancing can change assignments from older versions even with the same seed. Regenerate the primary and sensitivity outputs together.

## Input contract

### Images

Put original JPG, JPEG, PNG, TIF, or TIFF files below `input/images/`. Images may be in subfolders. The filename stem must match the image identifier in the metadata after removal of the file extension and simple trailing delimiters.

The default extractor assumes a bright otolith on a darker background. Review the source extractor configuration before using a different polarity, microscope setup, orientation convention, or image scale.

### Metadata

Put one or more semicolon-delimited CSV files below `input/metadata/zones/`. Each file represents a geographic or experimental class and must contain at least:

- `image_id`: image filename stem;
- `population`: class label;
- `group_id` or a field that can be used to define the independent validation group.

Optional biological fields are mapped in `config/analysis_config.yml`: age, length, weight, sex, maturity, and sampling year. Change those mappings to match your study.

The default configuration expects two classes. Change `expected_zone_count` when using another number of classes. The pipeline removes rows whose class label matches the configured `exclude_population_regex` and stops when the number of remaining classes is not as expected.

## Run the benchmark

Open `otolith-preprocessing-benchmark.Rproj` in RStudio and run the following commands from the project root.

### 1. Run software tests

```r
source("scripts/00_run_checks.R")
```

These tests use synthetic contours and do not analyze biological data. For a complete demonstration, run `Rscript tests/test_end_to_end.R` from the project directory. It generates 30 synthetic contours in a temporary folder, tests grouped classification and smoothing, compares sequential and parallel predictions when available, and runs a separate two-class example. The temporary files are removed after the test.

### 2. Prepare inputs

```r
source("scripts/01_prepare_inputs.R")
```

Stage 1 saves the source grouping value in `fish_reference_candidate` and leaves `group_id` blank for review. Keep identifier columns formatted as text when editing CSV files to preserve leading zeros. Review the generated linkage report and complete the `group_id` field in `working/manifest_review.csv` using a verified independent sampling unit. Do not use row numbers. Use a fish identifier when the intended prediction target is a new fish, or a haul, tow, or survey group when the intended target is a new sampling event.

### 3. Extract contours

```r
source("scripts/02_extract_contours.R")
```

Inspect the contour-quality outputs and previews before continuing. The extractor works on staged copies, not on the original images.

### 4. Build the analysis manifest

```r
source("scripts/03_build_analysis_manifest.R")
```

### 5. Run the primary preprocessing experiment

```r
source("scripts/04_run_benchmark.R")
```

This produces the four matched preprocessing conditions using the same specimens, descriptor settings, classifier, and grouped folds. The entry point protects completed runs identified by `scientific_report.md`. For another experiment set `output_dir` to a fresh directory such as `results/run-02` and keep it unchanged through Stages 5 and 6. Input linkage reports use their own configured paths.

The primary and smoothing analyses apply physical calibration only when all included rows have finite, positive pixel sizes along both axes and share a single nonempty unit. Otherwise both analyses use pixels throughout. Keep the manifest and calibration settings unchanged between runs of these stages.

### 6. Run optional biological sensitivity analysis

```r
source("scripts/05_assess_biological_covariates.R")
```

This compares EFD-only models with EFD-plus-biology models. The result is an incremental predictive association, not a causal effect.

### 7. Run optional smoothing sensitivity analysis

```r
source("scripts/06_assess_smoothing.R")
```

This evaluates the six configured iteration levels under scale-retained and shape-only conditions. The highest observed score is a sensitivity result, not a validated optimum, unless a nested or independent selection design is added.

## Interpretation principles

The benchmark is a preprocessing experiment, not a stock-identification guarantee. A difference in classification can result from biological structure, age or size composition, sampling design, image acquisition, magnification, contour extraction, or technical artefacts. If image coordinates are not calibrated to a common physical unit, scale-retained performance must not be described as a direct biological size effect.

Grouped validation estimates performance for the held-out grouping unit. It does not automatically estimate transfer to new years, vessels, surveys, regions, instruments, or species. Independent validation should match the intended deployment target.

Contour quality must be reviewed visually. An `accepted` automated QC status means only that configured checks did not identify a problem; it is not a biological truth label.

## Main configuration controls

Important settings are in `config/analysis_config.yml`:

- `point_count`: contour resampling resolution;
- `harmonics`: primary Fourier/EFD resolution;
- `smoothing_radius` and `smoothing_passes`: primary one-pass smoothing;
- `smoothing_sensitivity_iterations`: sensitivity-grid levels;
- `scale_statistic`: scale-removal statistic;
- `requested_folds` and `repetitions`: grouped validation design;
- `parallel_workers`: maximum parallel workers;
- `biological_numeric_predictors` and `biological_categorical_predictors`: optional covariates.

## Data and software availability

The source plaice image and metadata collection used in the motivating study is available from SEANOE, DOI `10.17882/91023`. Users applying this repository to other data are responsible for confirming image-data permissions and for providing the appropriate dataset citation.

The audited contour-extraction workflow is distributed in `R/extraction/` with its accompanying license and provenance documentation. The repository-specific scripts are released under the MIT License. Do not commit restricted images, personal data, unpublished metadata, or generated results unless you have permission to redistribute them.

## Citation

If you use this workflow, cite the repository release and the relevant methodological sources, including Campana and Casselman (1993) for otolith shape analysis, Kuhl and Giardina (1982) for elliptic Fourier descriptors, and Libungan and Pálsson (2015) for ShapeR-style contour processing.

## License

The repository code is released under the MIT License. The SEANOE dataset and the audited extractor may have their own terms; consult their source records before redistribution.
