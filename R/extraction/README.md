# Contour extraction for this benchmark

Run `Rscript scripts/02_extract_contours.R` from the repository root after staging inputs. Edit `settings.R` for extraction thresholds. The entry point `extract_contours.R` loads the original v4.2 code in order, from setup through batch export. The original single-file implementation is preserved in Git at `d263690`.

The following upstream documentation describes the standalone version. Its single-file commands and directory layout refer to that original release.

---

# Parallel Otolith Contour Extraction for Morphometrics

A robust, performance-oriented R pipeline for extracting bright otolith contours from image collections. The pipeline was designed for the SEANOE otolith-image workflow and processes images independently with cross-platform parallel execution.

The method uses a fast global thresholding stage first. It invokes local adaptive thresholding only for absent or uncertain global results. Candidate masks are screened using region-of-interest constraints, connected-component measurements, a high-threshold core, object-support evidence, and contour diagnostics. The pipeline exports raw contours, selected contours, normalized contours, morphometric measurements, elliptic Fourier descriptors when available, diagnostic tables, and visual quality-control previews.

> **Important:** The pipeline is intended to support morphometric analysis. Always inspect the generated QC tables and previews before using accepted contours in downstream biological analyses.

## Features

- Processes JPEG, PNG, and TIFF images.
- Reads images from multiple population folders in one batch.
- Uses bright-foreground segmentation with dark-background assumptions.
- Tests Otsu and quantile-based global thresholds.
- Uses a conditional local adaptive-threshold fallback.
- Rejects likely background rectangles, detached debris, inner bright islands, and ROI-edge objects.
- Uses candidate consensus and mask intersection-over-union to identify unstable selections.
- Supports optional watershed splitting for likely merged objects.
- Applies conservative mask repair and feature-preserving contour smoothing.
- Computes topology, self-intersection, jump, radial-spike, perimeter-to-hull, support-overlap, and orientation diagnostics.
- Produces centered and scaled contours with configurable alignment and reflection behavior.
- Uses `future::multisession`, which is suitable for RStudio, Windows, macOS, and Linux.
- Exports a calibration template for manual review and future parameter optimization.
- Optionally exports elliptic Fourier descriptors through `Momocs`.

## Repository layout

The script expects the following project structure:

```text
project-root/
├── Resources/
│   ├── population_1/
│   │   ├── image_001.jpg
│   │   ├── image_002.tif
│   │   └── ...
│   ├── population_2/
│   │   ├── image_101.png
│   │   └── ...
│   └── ...
├── Results/
│   └── Contours/
└── contour_extraction_parallel_v4_2_vertical.R
```

`Resources/` must exist and must contain at least one immediate subfolder. Each immediate subfolder is treated as a population or group. The script does not recursively search through deeper subfolder levels.

`Results/Contours/` is created automatically. Existing files with the same names may be overwritten, so use a separate output directory or archive previous results before rerunning a batch.

## Requirements

### Software

- R version 4.1 or newer is recommended.
- Bioconductor and the `EBImage` package.
- CRAN packages `future` and `future.apply`.
- Optional: `Momocs` for elliptic Fourier descriptor export.
- A graphical interface is useful when allowing the script to open a folder chooser in interactive R sessions.

### Install dependencies

Run the following commands once in R:

```r
install.packages(c("future", "future.apply"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("EBImage")

# Optional: required only when compute_efd = TRUE and EFD files are wanted.
install.packages("Momocs")
```

The script stops at startup if `EBImage`, `future`, or `future.apply` is unavailable. `Momocs` is optional; if it is not installed, the rest of the pipeline still runs and EFD files are not written.

## Input image requirements

The default configuration assumes that the biological object is brighter than its background. Images should therefore have a sufficiently visible bright otolith against a comparatively dark background.

Supported file extensions are:

| Extension | Supported |
|---|---:|
| `.jpg` | Yes |
| `.jpeg` | Yes |
| `.png` | Yes |
| `.tif` | Yes |
| `.tiff` | Yes |

File matching is case-insensitive. The filename without its extension becomes the image identifier used in output filenames. For example, `image_001.jpg` produces files named `image_001.csv` or `image_001.png` in the relevant result folder.

The default biological and acquisition assumptions are:

| Assumption | Default |
|---|---|
| Foreground polarity | Bright |
| Otolith side | Left |
| ROI edge rejection | Enabled |
| Minimum object area | 0.1% of image area |
| Maximum object area | 45% of image area |
| Normalization | Centered and scaled; original image orientation preserved |
| Resampled contour points | 256 |
| Parallel workers | 2, capped below the detected logical-core count |

If your images use a dark otolith on a bright background, have a different acquisition geometry, or contain objects that routinely touch the ROI edge, review and change the configuration before processing.

## Running the pipeline

### Option 1: Run from RStudio

1. Create the project directory and the `Resources/` population folders.
2. Copy the R script into the project root.
3. Place images in the appropriate population folder.
4. Open the script in RStudio.
5. Set `project_path` before sourcing the script:

```r
project_path <- "/absolute/path/to/project-root"
source("/absolute/path/to/project-root/contour_extraction_parallel_v4_2_vertical.R")
```

On an interactive system, if `project_path` is not defined, the script attempts to open a folder-selection dialog. In a non-interactive session, it uses the current working directory.

### Option 2: Run from an R console

```r
setwd("/absolute/path/to/project-root")
project_path <- getwd()
source("contour_extraction_parallel_v4_2_vertical.R")
```

The script is source-driven. It does not define a command-line argument interface. For reproducible runs, define `project_path` explicitly rather than relying on the current working directory or the graphical folder chooser.

### Option 3: Run non-interactively with `Rscript`

Create a small launcher file named `run_contour_extraction.R`:

```r
project_path <- normalizePath("/absolute/path/to/project-root", mustWork = TRUE)
source(file.path(project_path, "contour_extraction_parallel_v4_2_vertical.R"))
```

Then run:

```bash
Rscript run_contour_extraction.R
```

Keep the launcher and the main script under version control. Do not hard-code private or machine-specific paths in the main processing script if the repository will be shared.

## Processing workflow

For each input image, the pipeline performs the following logical stages:

1. It reads the image and converts it to grayscale.
2. It defines an ROI and excludes objects touching the configured ROI margin.
3. It generates global candidates using Otsu, q50, q60, and q70 thresholds.
4. It uses the q70 candidate as a high-intensity core when screening lower-threshold candidates.
5. It applies an independent blurred object-support mask to reject detached background components and unsupported inner regions.
6. It invokes local adaptive thresholding only when the global candidates are absent or have low provisional confidence.
7. It scores candidates and selects the strongest valid biological-object hypothesis.
8. It optionally applies watershed splitting when a candidate appears to contain a likely merge.
9. It applies conservative mask repair and optional contour regularization.
10. It calculates contour and object diagnostics.
11. It normalizes the contour to the configured number of points.
12. It writes image-level outputs, candidate-level outputs, and batch-level metadata.

## Output structure

The script creates one result tree per population:

```text
Results/
└── Contours/
    ├── population_1/
    │   ├── csv/
    │   │   ├── raw_contours/
    │   │   ├── selected_contours/
    │   │   ├── normalized_contours/
    │   │   ├── candidate_summaries/
    │   │   ├── diagnostics/
    │   │   └── elliptic_fourier_descriptors/
    │   └── png/
    │       ├── selected_masks/
    │       ├── qc_previews/
    │       └── normalized_contour_previews/
    ├── population_2/
    └── _batch_metadata/
        ├── effective_configuration.csv
        ├── batch_extraction_diagnostics.csv
        ├── calibration_template.csv
        └── run_manifest.csv
```

### Per-image CSV files

| Folder | Contents |
|---|---|
| `csv/raw_contours/` | The initially extracted contour in image coordinates, with `x` and `y` columns. |
| `csv/selected_contours/` | The selected and post-processed contour in image coordinates, with `x` and `y` columns. |
| `csv/normalized_contours/` | The centered and scaled contour resampled to `n_resampled` points, with `x` and `y` columns. |
| `csv/candidate_summaries/` | Candidate-level segmentation and scoring information. |
| `csv/diagnostics/` | One image-level QC record containing status, flags, scores, geometric checks, normalization metadata, and processing times. |
| `csv/elliptic_fourier_descriptors/` | EFD coefficients when `compute_efd = TRUE` and `Momocs` is installed successfully. |

### Per-image PNG files

The default settings save normalized contour previews for all images. Selected masks and QC previews are saved only for images that are not accepted.

| Folder | Contents |
|---|---|
| `png/selected_masks/` | Binary mask for the selected object, subject to `save_masks`. |
| `png/qc_previews/` | Image-space contour verification and related QC visualization, subject to `save_previews`. |
| `png/normalized_contour_previews/` | Two-panel image-space and normalized-contour visualization, subject to `save_normalized_previews`. |

### Batch metadata

| File | Purpose |
|---|---|
| `effective_configuration.csv` | Complete configuration used for the run. |
| `batch_extraction_diagnostics.csv` | One combined diagnostic row per processed image. |
| `calibration_template.csv` | Copy of the batch diagnostics with blank columns for manual labels. |
| `run_manifest.csv` | Pipeline version, timestamps, image counts, status counts, runtime, package version, and parallel settings. |

## Quality-control statuses

Each successfully processed image receives one of two statuses:

| Status | Meaning |
|---|---|
| `accepted` | No configured QC flag was triggered. This does not replace visual inspection. |
| `review` | At least one QC flag was triggered and the image should be manually inspected. |

Images that fail during processing receive `rejected` in the diagnostic output, together with the error message. A rejected image may have no valid contour output.

The following conditions can produce a `review` status:

- Low contour confidence.
- Invalid contour geometry.
- Excessive radial spike magnitude or frequency.
- Self-intersection.
- Ambiguous orientation caused by a near-circular shape.
- Mask repair or contour smoothing being applied.
- Disagreement between close candidate hypotheses.
- A configured local-fallback review requirement.
- Object-support centroid mismatch.
- Weak overlap with the independent object-support mask.
- Unavailable object-support evidence when the support gate is enabled.

The exact flags are stored in the `review_flags` column of the diagnostics files. Multiple flags are separated by semicolons.

## Manual review procedure

After a run:

1. Open `Results/Contours/_batch_metadata/batch_extraction_diagnostics.csv`.
2. Sort by `status`, `confidence`, and `review_flags`.
3. Inspect the corresponding PNG files for all `review` and `rejected` records.
4. Compare the selected contour with the visible biological boundary.
5. Record decisions in `calibration_template.csv` using the supplied fields:

| Column | Suggested values |
|---|---|
| `manual_status` | `accepted`, `review`, or `rejected` |
| `manual_defect_class` | For example, `inward_boundary`, `debris`, or `merge` |
| `manual_boundary_score` | A value from 0 to 1 describing agreement with the visible boundary |
| `manual_notes` | Free-text explanation of the decision |

Do not treat an `accepted` status as a guarantee that the contour is biologically correct. The status indicates that the configured automatic checks did not identify a problem.

## Configuration

All user-facing settings are in the `CONFIG` list near the beginning of the script. The most important settings are summarized below.

| Setting | Default | Purpose |
|---|---:|---|
| `polarity` | `"bright"` | Defines the expected foreground polarity. |
| `roi_margin` | `0.01` | Excludes a narrow margin around the image ROI. |
| `min_area_fraction` | `0.001` | Rejects very small components. |
| `max_area_fraction` | `0.45` | Rejects components that occupy too much of the image. |
| `fast_threshold_methods` | `c("otsu", "q50", "q60", "q70")` | Global candidate thresholds. |
| `use_local_fallback` | `TRUE` | Enables adaptive thresholding for uncertain global results. |
| `fallback_confidence` | `0.78` | Confidence below which the local fallback is used. |
| `candidate_consensus_min_iou` | `0.88` | Minimum overlap expected among close competitors. |
| `enable_mask_repair` | `TRUE` | Enables conservative post-selection mask repair. |
| `use_watershed_fallback` | `FALSE` | Enables optional splitting of suspected merged objects. |
| `n_resampled` | `256` | Number of points in normalized contours. |
| `review_confidence` | `0.75` | Confidence below which an image is flagged for review. |
| `save_previews` | `"review_only"` | Saves QC previews for all, review-only, or no images. |
| `save_normalized_previews` | `"all"` | Controls normalized contour preview output. |
| `save_masks` | `"review_only"` | Controls selected mask output. |
| `compute_efd` | `TRUE` | Requests elliptic Fourier descriptors. |
| `efd_harmonics` | `20` | Number of EFD harmonics. |
| `workers` | `2` | Requested number of parallel workers. |
| `future_scheduling` | `2` | Number of scheduling chunks per worker. |

### Orientation and normalization

The default mode is:

```r
otolith_side = "left"
normalization_alignment_mode = "original_image"
normalize_orientation = "vertical"
normalization_reflection = "none"
```

In `original_image` mode, the normalized contour is centered and scaled but is not rotated or mirrored. The preview displays the vertical coordinate using `-y` as a Cartesian plotting convention. This display inversion does not itself modify the exported normalized CSV coordinates.

For analyses requiring rotational standardization, use `pca_vertical` or `pca_horizontal` after validating the orientation convention on an independently labelled subset.

### Parallel processing and memory

The script uses independent R sessions through `future::multisession`. It limits the worker count to the detected logical cores minus the optional `OTOLITH_RESERVE_LOGICAL_CORES` value. The project sets this reserve to zero and requests eight workers, so an eight-logical-core computer can use eight workers. The requested value in `CONFIG$workers` remains an upper bound, not always the actual number used.

Use eight workers only when memory is sufficient for eight independent R sessions. Reduce `OTOLITH_WORKERS` or set `OTOLITH_RESERVE_LOGICAL_CORES=1` if Windows/RStudio becomes unresponsive. Check memory use on a representative image batch; the script comments recommend keeping memory below approximately 80% of available RAM.

## Reproducibility recommendations

For each published or archived run, retain:

- The exact R script version.
- The input image dataset or a stable dataset identifier.
- `effective_configuration.csv`.
- `run_manifest.csv`.
- `batch_extraction_diagnostics.csv`.
- The manually completed calibration template.
- The R version and package versions, especially `EBImage`, `future`, `future.apply`, and `Momocs` when EFDs are used.
- Any changes made to the default configuration.

The pipeline records `EBImage` version, pipeline version, worker settings, and run timestamps in `run_manifest.csv`. It does not automatically create a Git commit or record every external system detail, so repository users should also record the commit hash used for each analysis.

## Troubleshooting

### `EBImage is required`

Install Bioconductor and `EBImage`:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("EBImage")
```

Restart R and rerun the script.

### `Parallel execution requires future and future.apply`

Install the missing CRAN packages:

```r
install.packages(c("future", "future.apply"))
```

### `Resources folder not found`

Confirm that the selected `project_path` contains a folder named exactly `Resources`:

```r
project_path <- "/absolute/path/to/project-root"
file.exists(file.path(project_path, "Resources"))
```

### `No population subfolders found in Resources/`

Create at least one immediate subfolder under `Resources/` and place supported images in it. For example:

```text
Resources/
└── population_1/
    └── image_001.jpg
```

### Many images are marked `review`

Inspect `review_flags` first. Common causes include poor contrast, image polarity different from the default, detached debris, merged objects, object-support mismatch, near-circular orientation, or an overly strict configuration. Review a labelled subset before changing thresholds globally.

### No EFD files are produced

Install `Momocs` and confirm that `compute_efd = TRUE`:

```r
install.packages("Momocs")
```

EFD generation is optional and does not prevent contour and diagnostic outputs from being created.

### The script is slow or runs out of memory

Reduce `CONFIG$workers`, process a smaller batch, reduce preview and mask output, and confirm that images are not unnecessarily large. Start with:

```r
CONFIG$workers <- 2L
CONFIG$save_previews <- "review_only"
CONFIG$save_masks <- "review_only"
```

## GitHub publishing checklist

Before publishing, check the following:

- Rename the script to a stable repository filename if required.
- Add this README as `README.md`.
- Add a suitable license file.
- Add a `.gitignore` that excludes generated results and local R files.
- Do not commit private, sensitive, or restricted image data without permission.
- Add a citation file if the method or dataset should be cited.
- Include a small public example dataset only if redistribution is permitted.
- Record the exact input-data source and access date.
- Run the pipeline once from a clean R session and confirm that the documented commands work.

A suitable `.gitignore` for the repository is:

```gitignore
# Generated pipeline outputs
Results/

# Local input data
Resources/

# R user and workspace files
.Rhistory
.RData
.Rproj.user/
*.Rproj

# Operating-system files
.DS_Store
Thumbs.db

# Local logs and temporary files
*.log
*.tmp
```

If the repository is intended to include a public example dataset, remove or narrow the `Resources/` rule and commit only the permitted example files.

## Git commands

From the repository root:

```bash
git init
git add README.md contour_extraction_parallel_v4_2_vertical.R .gitignore
git commit -m "Add parallel otolith contour extraction pipeline"
git branch -M main
git remote add origin https://github.com/YOUR_USERNAME/YOUR_REPOSITORY.git
git push -u origin main
```

If the GitHub repository already exists and contains files, clone it first, copy the script and README into the cloned directory, then commit and push:

```bash
git clone https://github.com/YOUR_USERNAME/YOUR_REPOSITORY.git
cd YOUR_REPOSITORY
# Copy the R script and README.md into this directory.
git add README.md contour_extraction_parallel_v4_2_vertical.R .gitignore
git commit -m "Document contour extraction pipeline"
git push origin main
```

Replace `YOUR_USERNAME` and `YOUR_REPOSITORY` with the actual GitHub values. GitHub authentication may require a personal access token or SSH configuration.

## Limitations

The pipeline assumes that segmentation can be inferred from intensity and connected-component evidence. It is not a substitute for manual annotation or expert review. Performance can change with microscope settings, illumination, background texture, scale, object polarity, image compression, and biological variation.

The default parameters were designed for a specific otolith-image workflow and should be validated before being transferred to a new instrument, population, species, or acquisition protocol. Thresholds, area limits, support-gate parameters, smoothing settings, and orientation conventions may require recalibration.

The `accepted` and `review` labels are automated QC outcomes, not biological truth labels. Use the calibration template and an independently labelled validation subset to assess accuracy and tune the pipeline.

## Citation and data source

The script comments identify the SEANOE otolith dataset and the software documentation used by the method. Add the final dataset citation, software version, repository DOI, and manuscript citation here when the project is formally published.

## References

[1]: https://www.seanoe.org/data/00798/91023/ "SEANOE otolith-image dataset"

[2]: https://bioc.r-universe.dev/EBImage "EBImage Bioconductor package documentation"

[3]: https://rdrr.io/bioc/EBImage/man/thresh.html "EBImage adaptive threshold documentation"

[4]: https://rdrr.io/bioc/EBImage/man/bwlabel.html "EBImage connected-components documentation"

[5]: https://rdrr.io/bioc/EBImage/man/ocontour.html "EBImage contour extraction documentation"

[6]: https://momx.github.io/Momocs/reference/efourier.html "Momocs elliptic Fourier descriptor documentation"
