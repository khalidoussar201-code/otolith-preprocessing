# Specimen metadata

**Project authors** · Omar Ben Cherif and Khalid Oussar

Place UTF-8 CSV files here, one per population. The [default configuration](../../../config/analysis_config.yml) uses semicolons, decimal commas and two populations. Each row describes one image. The following fictional rows correspond to the [example image tree](../../images/README.md).

**Example file `north.csv`**

```csv
image_id;population;group_id;age;length;weight;sex;maturity;year
N001;North;0001;3;245;152,5;F;2;2021
N002;North;0002;4;271;181,0;M;3;2021
```

**Example file `south.csv`**

```csv
image_id;population;group_id;age;length;weight;sex;maturity;year
S001;South;0003;3;239;144,0;M;2;2021
S002;South;0004;4;263;174,5;F;3;2021
```

These four rows illustrate the format only. For a runnable example without images, use [the synthetic integration test](../../../tests/test_end_to_end.R).

## Field definitions

| Column | Meaning and checks |
| --- | --- |
| `image_id` | Required unique filename stem. Import identifiers as text in spreadsheets. |
| `population` | Required class label. The default exclusion expression matches labels containing “other” or “unknown”, ignoring case. |
| `group_id` | Candidate independent sampling unit. Supply a verified ID for every retained image before Stage 03. |
| `age`, `length`, `weight` | Optional numeric values in years, millimetres and grams. Convert measurements before import. |
| `sex`, `maturity`, `year` | Optional categorical sex and maturity codes and numeric sampling year. Document the codes used. |
| `pixel_size_x`, `pixel_size_y`, `calibration_unit` | Optional physical units per pixel on both axes and a common unit such as `mm`. Missing or inconsistent calibration triggers pixel coordinates across the analysis. |

Change the source-column mappings and `expected_zone_count` for your study. Git ignores local CSV files.

## Verify independence before classification

Stage 01 copies the configured group source into `fish_reference_candidate` and leaves `group_id` blank in `working/manifest_review.csv`. Confirm the sampling unit before filling that field. For prediction on new fish, keep every image of a fish together. For transfer to new hauls, keep all fish from a haul together. Avoid row numbers and identifiers that restart within each file.

Grouped validation requires at least two independent groups per population. The smallest class's group count limits the number of folds. Inspect the [saved assignments](../../../results/README.md) after fitting.
