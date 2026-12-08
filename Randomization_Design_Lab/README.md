# Randomization Design Lab

The app compares complete, stratified, covariate-adaptive, and response-adaptive
procedures in a shared multicenter setting. It reports treatment allocation
balance, temporal balance, covariate balance, correct guess probability, and
binary outcome estimation and testing summaries.

## Predictability

Correct guess probability uses the same convergence strategy as Figure 1 and
the manuscript's worked comparison. Before each assignment, the observer
guesses the treatment with fewer previous assignments within the current center.
At tied counts, a random guess contributes expected success 0.5. Other guesses
score one when correct and zero when incorrect. Scores are averaged across
participants within each replicate. The plot displays their distribution
across replicates on the full 0 to 1 scale.

The observer uses no knowledge of the allocation rule, its parameters,
covariates, outcomes, or other centers' assignments. Under independent equal
allocation, the exact expected correct guess probability is 0.5. Individual
simulation estimates may fall above or below that benchmark.

## Relationship to the Worked Comparison

The app generates a new enrollment stream in each replicate and uses binary
outcomes. The manuscript's worked comparison uses fixed participant datasets
and a continuous outcome. App results are conditional on its selected settings.
Bias, empirical standard error, confidence interval coverage, and rejection
rates compare unadjusted and adjusted analyses. Under a zero treatment effect,
rejection estimates type I error. Under a nonzero effect, its interpretation
as power requires appropriate type I error control.

## Verification

The R source is embedded in `app.json`. From this folder, run:

```sh
Rscript verify_convergence_guessing.R
```

The checks cover the exact complete-randomization benchmark, ties, center-local
information, absence of future information, preservation of the random number
generator state, and integration with all five displayed procedures.

The original tutorial software is distributed under the [MIT license](../LICENSE).
