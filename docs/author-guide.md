# Methods and reporting guide

**Project authors** · Omar Ben Cherif and Khalid Oussar

Use this guide to trace a reported result from the [reviewed manifest](../working/README.md) to the [output tables](../results/README.md). The [benchmark runner](../R/run_benchmark.R) defines the analysis order. The [module loader](../R/load_benchmark.R) lists the implementation files.

## Study design

Define the target population and the unit that must be unseen at prediction time. Images from one fish share a group for a new-fish evaluation. Use a haul or survey identifier when the question concerns transfer to a new sampling event. Report the number of groups per class alongside specimen counts.

Stage 04 retains a common specimen set across the four conditions. A specimen that fails one transformation is excluded from every condition. Reconcile the linkage reports, manual decisions and exclusion log before computing retention rates.

## Geometry and scale

[Calibration](../R/inputs/manifest.R) multiplies each coordinate by its axis-specific physical pixel size when every input row under consideration has valid positive sizes and a common nonempty unit. Otherwise the analysis uses pixel coordinates throughout. A scale effect in pixels may reflect acquisition settings.

[Preprocessing](../R/contours/preprocess.R) removes duplicate closure points, aligns the major axis using perimeter-weighted moments, fixes traversal direction and starts at the rightmost extremum. It then samples 256 equally spaced positions along the perimeter by default and centers the resulting points. Inspect axis ratios and sign ambiguity for nearly circular or symmetric outlines.

For centered points $p_i=(x_i,y_i)$, the default primary smoother replaces each point with the mean of its two neighbours and itself. Indices wrap around the contour. Shape-only conditions divide each point by the root-mean-square radius computed **after** any smoothing.

$$
r = \sqrt{\frac{1}{N}\sum_{i=1}^{N}(x_i^2+y_i^2)}, \qquad q_i = p_i/r.
$$

The resulting RMS radius is one. This removes uniform scaling. Size-related differences in shape can remain. The YAML entry `scale_statistic` describes the implemented RMS rule. Changing its label alone cannot select another normalization method.

## Elliptic Fourier descriptors

The [descriptor implementation](../R/contours/fourier_descriptors.R) treats the outline as a closed, piecewise-linear curve. Let $s$ be distance along its perimeter $T$, and let $\theta_h=2\pi h s/T$. Omitting the constant translation term, the harmonic representation is

$$
\begin{pmatrix}x(s)\\y(s)\end{pmatrix}
\approx \sum_{h=1}^{H}
\begin{pmatrix}a_h & b_h\\c_h & d_h\end{pmatrix}
\begin{pmatrix}\cos\theta_h\\\sin\theta_h\end{pmatrix}.
$$

The code computes coefficients from segment slopes and changes in sine and cosine at segment endpoints. Each harmonic contributes four features. The default $H=20$ yields 80 columns per specimen and condition. Keep harmonic count and point count fixed across comparisons.

## Validation and uncertainty

1. [Grouped splits](../R/validation/grouped_folds.R) limit the requested fold count to the available class support. Every training split must contain every population. The default requests ten folds and five repetitions.
2. [Cross-validation](../R/validation/cross_validation.R) reuses each split across all four conditions. The [ridge multinomial model](../R/validation/multinomial_model.R) standardizes features using the training fold. Default weight decay is 0.01.
3. [Scoring](../R/validation/metrics.R) pools held-out predictions within a repetition. Balanced accuracy averages class recall. Macro-F1 averages class F1. The primary estimates average repetition scores.
4. [Paired comparisons](../R/validation/compare_conditions.R) resample independent groups with replacement, retaining the predictions for each sampled group across conditions and repetitions. The default requests 1,000 draws. Draws missing a class are discarded. Percentile intervals use the 2.5th and 97.5th percentiles and require at least 20 valid draws.

The smoothing-by-scale interaction is the smoothed-minus-baseline score under shape-only processing minus the same difference with scale retained. A positive interaction means smoothing helped more, or hurt less, after scale removal. The intervals condition on fitted predictions and omit variation from retraining. Repeated predictions of one fish remain dependent.

## Sensitivity analyses

**Biological covariates.** [Encoding](../R/biology/encode_covariates.R) derives imputation and category handling from training rows. [Model comparisons](../R/biology/compare_models.R) measure the held-out change from adding biology to the descriptor model. Interpret the change as incremental predictive association. Correlated covariates complicate individual omission effects.

**Smoothing intensity.** The [iteration grid](../R/smoothing/build_features.R) starts each level from the same resampled outline. Each update weights the previous, current and next points by 0.25, 0.50 and 0.25. The [comparisons](../R/smoothing/compare_iterations.R) use zero iterations as the reference for each scale treatment. This filter differs from the equal-weight primary smoother. Selecting the best level on these predictions requires independent or nested evaluation before claiming an optimum.

## Manuscript checklist

- Identify the dataset, sampling design, imaging protocol, anatomical side, calibration, inclusion criteria and review procedure.
- Report actual class and group counts, achieved folds, seeds, repetitions, preprocessing settings, classifier settings and valid bootstrap draws.
- Show class-specific outcomes, paired effects and their intervals alongside aggregate scores. State which analyses were exploratory.
- Archive the Git revision, effective extraction configuration, reviewed manifest and run metadata. Cite the [software and methods](../README.md#citation) used for the analysis.
