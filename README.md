# Randomization Tutorial Companion Materials

Static Shinylive exports and reproducibility materials for the companion
resources of the randomization tutorial.

## Companion Apps

- Complete randomization: `complete_rand/`
- Comparing complete and restricted procedures: `compare_rand/`
- Randomization Design Lab: `Randomization_Design_Lab/`

Published app URLs:

- <https://katatam.github.io/randomization/complete_rand/>
- <https://katatam.github.io/randomization/compare_rand/>
- <https://katatam.github.io/randomization/Randomization_Design_Lab/>

## Information about Figure 1

Short explanations of all 11 plotted procedures, their settings, the simulation
methods, and source code for Figure 1 are in `figure1_balance_unpredictability/`.
Titled *The balance–unpredictability trade-off*, the figure assesses temporal
balance through the proportion of enrollment steps with absolute cumulative
treatment count imbalance of at least two. Unpredictability is one minus the
correct guess probability under the Blackwell-Hodges convergence strategy.
This strategy uses only previous assignments within the current center,
guessing the underrepresented treatment and guessing at random at tied counts.
The manuscript's worked comparison uses the same strategy separately within
each center; knowledge of the allocation rule is not assumed.
The coordinates and Monte Carlo intervals are conditional on the specified
sample size, procedure parameters, and guessing strategy.

Published page:

<https://katatam.github.io/randomization/figure1_balance_unpredictability/>

That folder includes:

- `figure1_balance_unpredictability_mcse.R`: simulation and plotting script.
- `figure1_balance_unpredictability_mcse.csv`: plotted means and Monte Carlo
  standard errors.
- `balance_unpred_gradient_check.png`: generated Figure 1 image.
- `balance_unpred_gradient_check.pdf`: vector figure for publication.
- `index.html`: short browser-readable explanation for GitHub Pages.

## Worked Comparison

The [worked comparison](https://katatam.github.io/randomization/worked_comparison/)
contains the full simulation and verification scripts, simulated participant
data, saved results, and generated manuscript tables. Its README documents
the baseline, outcome trend, alternative center configuration and selection
scenario, the treatment effect, analysis models and Monte Carlo uncertainty.
It runs independently of the manuscript source.

## Decision Guide

The [decision guide](decision_guide/) includes its vector PDF and native
LaTeX/TikZ source.

## License

The original tutorial software and accompanying software documentation are
distributed under the [MIT license](LICENSE). Third party dependencies retain
their respective licenses. Manuscript text and teaching materials retain
their existing rights.
