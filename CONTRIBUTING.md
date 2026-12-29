# Contributing to the benchmark

**Project authors** · Omar Ben Cherif and Khalid Oussar

Use the [quick start](README.md#quick-start) to set up R. For changes to a scientific method or default threshold, open an issue describing the research question, the current behaviour and the expected effect on the comparison.

## Where changes belong

- Put reusable functions under `R/` and register new benchmark modules in [the loader](R/load_benchmark.R). Keep numbered scripts focused on running stages.
- Keep extractor functions in [R/extraction](R/extraction/README.md). Its private environment isolates geometry conventions from the benchmark.
- Add synthetic cases under [tests](tests/) and document new settings, files and interpretation in the [author guide](docs/author-guide.md) or [results guide](results/README.md).

## Run the checks

From the repository root, run the same checks as [continuous integration](.github/workflows/r-tests.yml) in a shell with Rscript on the path.

```sh
set -e
Rscript scripts/00_run_checks.R
Rscript scripts/04_run_benchmark.R --self-test
Rscript scripts/06_assess_smoothing.R --self-test
for test in tests/test_*.R; do Rscript "$test"; done
git diff --check
```

The extractor test checks loading and geometry without reading images. For segmentation changes, also review representative images you have permission to use. Describe the review and any limitations in the pull request.

## Submit a change

1. Use a branch and keep each commit focused on one change. Separate formatting from changes to calculations.
2. Explain how the change affects geometry, specimen inclusion, group assignments, scores or reproducibility. Keep specimens and validation folds paired when comparing preprocessing conditions.
3. Include a reproducible synthetic example, the commands run and the R version. Identify any skipped checks and explain why.
4. Review `git diff --cached` before committing. Exclude study images, private metadata, generated results, credentials and machine-specific paths.
