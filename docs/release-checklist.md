# Release checklist

**Project authors** · Omar Ben Cherif and Khalid Oussar

Use this checklist for each public software version. Record the release candidate's commit hash and the evidence for each check.

## Scientific review

- [ ] Compare the [methods guide](author-guide.md) against the implemented transformations, folds and bootstrap procedure.
- [ ] Review the [configuration](../config/analysis_config.yml) and [extractor settings](../R/extraction/settings.R). Describe changes that could alter published results or invalidate saved folds.
- [ ] Confirm that the [example metadata](../input/metadata/zones/README.md) are fictional. Review segmentation on authorized representative images and record any untested acquisition conditions.
- [ ] Distinguish synthetic software checks from validation on biological specimens in the release notes.

## Reproduce the candidate

- [ ] Start from a clean clone of the candidate revision. Follow the [installation instructions](../README.md#installation) and record the operating system, R version and package versions.
- [ ] Run the [complete synthetic suite](../CONTRIBUTING.md#run-the-checks) and check the [CI workflow](../.github/workflows/r-tests.yml) for that revision.
- [ ] Verify the full dependency restore and Stage 02 separately. CI exercises the synthetic analysis path.
- [ ] Check relative links, mathematical notation, workflow rendering and badge targets in the repository preview.

## Attribution and data permissions

- [ ] Confirm authorship, version, release date and repository URL in [CITATION.cff](../CITATION.cff). Update README badges and citation links after a repository rename.
- [ ] Review the [project license](../LICENSE), [extractor license](../R/extraction/LICENSE), method references and dataset terms.
- [ ] Inspect tracked files, Git history and release attachments for restricted data, identifiers, personal paths, credentials and unpublished results.

## Publish and archive

- [ ] Summarize scientific changes, migration steps, test coverage and known limitations in the release notes.
- [ ] Tag the reviewed revision with the version in the citation metadata. Verify the release archive contains the project file, lockfile, source, tests and documentation.
- [ ] If depositing the release in a software archive, verify the version-specific DOI before adding it to the citation. Keep the dataset DOI separate.
