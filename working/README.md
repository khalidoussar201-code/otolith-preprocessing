# Staging and manual review

**Project authors** · Omar Ben Cherif and Khalid Oussar

This directory contains local copies and review decisions. Git ignores generated files. Back up reviewed records separately so a new run cannot erase manual decisions.

| Path relative to this directory | Created by | What to do |
| --- | --- | --- |
| `combined_zone_metadata.csv` | Stage 01 | Check included rows, source filenames and image matches. |
| `manifest_review.csv` | Stage 01 | Verify `fish_reference_candidate`, enter `group_id` as text and preserve the staged paths. |
| `extraction_project/Resources/` | Stage 01 | Check that each population folder contains the expected staged images. |
| `extraction_project/Results/Contours/` | Stage 02 | Inspect [extraction diagnostics and previews](../R/extraction/README.md) before assembling the analysis manifest. |

## Handoff to Stage 03

Keep a separate record of excluded specimens and the reason for each decision. Remove excluded rows from the review copy before assembly. Stage 03 checks for a raw contour file and a completed group ID. It does not apply a filter on extraction status.

Compare `results/data_quality/metadata_contour_linkage.csv` with `input/manifest.csv`. Investigate missing contours before running classification. Both paths are relative to the repository root.

## Repeat a run

- **Repeat classification only.** Keep the extraction tree and manifest together. Choose a fresh `output_dir` under `results/` in the [configuration](../config/analysis_config.yml).
- **Repeat extraction.** Archive the existing `Results/Contours/` tree before Stage 02. Preserve the corresponding manifest and run settings. Recheck the new previews and rebuild the manifest.
- **Repeat staging.** Archive the review file, combined table, extraction project and linkage reports together. Stage 01 refuses to write into a populated `Resources/` folder. Verify the new ID matches before carrying over any decisions.

The original images remain in [the input directory](../input/images/README.md).
