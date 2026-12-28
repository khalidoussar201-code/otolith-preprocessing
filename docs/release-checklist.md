# GitHub publication description

## Short description

Reproducible R benchmark for testing how otolith-image and contour preprocessing choices affect morphometric classification.

## Suggested repository tagline

> Test smoothing, scale normalization, and contour-processing effects on morphometric classification with grouped validation.

## Suggested GitHub topics

`r` `otolith` `morphometrics` `elliptic-fourier-descriptors` `image-processing` `contour-analysis` `fish-stock-identification` `cross-validation` `reproducible-research` `fisheries`

## What makes the repository useful

The workflow holds the specimen set, classifier, descriptor resolution, and grouped validation design constant while changing preprocessing treatments. This makes it possible to distinguish a genuine classification difference from a difference caused by contour smoothing, scale removal, or another representation choice. It also measures geometric contour displacement so that a visually strong preprocessing change is not automatically interpreted as a biologically meaningful improvement.

## Scope

The repository is a reusable research template, not a universal stock-assignment tool. Users must adapt image polarity, metadata column mappings, calibration, grouping, and quality-control thresholds to their own species, instrument, and sampling design. Images and study data are intentionally excluded from the public code repository.

## Release checklist

Before making the GitHub repository public:

1. Verify the repository URL, version and release date in `CITATION.cff` after any GitHub rename.
2. Confirm the author name, affiliation, and preferred contact details.
3. Review the license of the audited contour extractor in `R/extraction/`.
4. Run `Rscript run_preprocessing_experiment.R --self-test` from a clean R session.
5. Confirm that no images, private metadata, manuscript drafts, or generated results are staged.
6. Add a release tag after the first successful external test.
7. Archive a release at Zenodo if a citable software DOI is required.
