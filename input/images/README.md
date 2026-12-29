# Study images

**Project authors** · Omar Ben Cherif and Khalid Oussar

Place original images in this directory or its subdirectories. Stage 01 searches recursively for JPG, JPEG, PNG, TIF and TIFF files. Stage 02 expects one bright otolith against a darker background. Check a representative set for debris, cropped margins and changes in magnification before running the full study.

## Match each image to a specimen

For the [example metadata](../metadata/zones/README.md), the image tree could look like this.

```text
input/images/
├── survey-a/
│   ├── N001.png
│   └── N002.png
└── survey-b/
    ├── S001.tif
    └── S002.tif
```

- Use a unique filename stem across the entire tree. `N001.png` and `n001.jpg` collide, even in different folders.
- Match the stem to `image_id`. Stage 01 ignores case and trims surrounding whitespace, trailing commas and recognized extensions. Preserve leading zeros in metadata.
- Assign different image IDs to repeated views of one fish. Keep those views together using the same verified validation group.

## Check staging

Run `Rscript scripts/01_prepare_inputs.R` from the repository root after adding metadata. Inspect `results/data_quality/metadata_image_linkage.csv` for unmatched rows. Each matched image is copied into [the working directory](../../working/README.md) according to the metadata class.

Git ignores the images. Keep an independent backup of the originals and record the acquisition protocol, image scale and data permissions.
