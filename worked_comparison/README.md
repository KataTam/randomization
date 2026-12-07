# Worked Comparison: Balance, Inference and Recruitment

Reproducibility materials for *Choosing and Evaluating Randomization Procedures:
A Tutorial*. The manuscript comparison uses 5,000 independent replicates per
procedure and scenario, with 100 participants in eight centers.

## Procedures and Scenarios

The procedures are complete randomization, an unstratified Wei urn, a
center-stratified Wei urn, and covariate-adaptive randomization using the
randomized Pocock-Simon approach. All target equal allocation. The urns use
five initial balls per treatment and add two opposite-treatment balls after
each assignment. The covariate-adaptive procedure starts with a balanced block
of four, uses equal weights for age category, disease stage category and center,
and assigns the treatment favored by the imbalance criterion with probability
0.64. The setup script retains the exact manuscript code and cutpoints.

The baseline has uneven center enrollment. Separate scenarios add a linear
outcome trend from -1 to +1, redistribute enrollment to 12 or 13 participants
per center, or introduce recruitment influenced by previous assignments.
The sensitivity analysis removing baseline prognostic effects is also retained.
These are illustrative settings with one factor varied at a time.

The outcome is continuous, with independent standard normal errors and fixed
baseline covariate contributions. Treatment A adds 0.5 outcome units relative
to B under the alternative. The null effect is zero. Analyses use ordinary least
squares, with and without adjustment for age, sex, numeric disease stage and
center. The trend scenario also evaluates adjustment for recruitment order.

Correct guess probability uses the Blackwell-Hodges convergence strategy,
applied separately within each center. Only previous assignments in that center
are available. The strategy guesses the underrepresented treatment, with random
guesses at ties contributing expected success 0.5. The same rule is used in
[Figure 1](../figure1_balance_unpredictability/).

In the selection scenario, an unmeasured prognostic characteristic contributes
+0.5 to expected outcomes when A has fewer previous assignments within the
center, -0.5 when B has fewer, and zero at ties. It is fixed before the current
assignment and omitted from the allocation rule and analyses. This specifies
a stress scenario conditional on access to allocation history and discretion
over recruitment. Even with complete randomization, earlier assignments can
influence later participants' prognosis under this mechanism.

## Reproduction

The original run used R 4.5.1, randomizeR 3.0.2, Minirand 0.1.3 and dplyr 1.1.4.
The recorded environment is in `simulation_session.txt`.

From this directory:

```r
install.packages(c("randomizeR", "Minirand", "dplyr"))
```

```sh
Rscript worked_design_comparison.R
```

This regenerates the baseline and all scenarios, saved CSV and RDS results,
and the three manuscript tables. The public setup file supplies the dataset
and allocation functions extracted from the manuscript. A separate copy of the
manuscript is unnecessary. The baseline allocation and outcome error seeds are
20261019 and 20261020. Alternative center data and allocations use 20261104
and 20261105.

A short execution check can use `Rscript worked_design_comparison.R 20`.
This writes files with a `worked_comparison_test_20` prefix and leaves the
5,000-replicate outputs intact. The small run is for code execution checks.

The saved results can be checked and the tables regenerated without rerunning
the simulations:

```sh
Rscript verify_worked_comparison.R
Rscript verify_worked_scenarios.R
Rscript verify_convergence_guessing.R
Rscript render_worked_comparison.R
```

## Outputs and Interpretation

- `simulated_participants_baseline.csv` and
  `simulated_participants_alternative_centers.csv`: the fixed simulated datasets.
- `worked_comparison_allocation.csv` and
  `worked_comparison_scenarios_allocation.csv`: allocation summaries and MCSEs.
- `worked_comparison_inference.csv` and
  `worked_comparison_scenarios_inference.csv`: estimation and testing summaries.
- Files ending in `_paired.csv`: paired differences in rejection rates relative
  to complete randomization and their MCSEs.
- Files ending in `_replicates.rds`: simulated datasets, allocations, replicate
  summaries, settings and session information.
- Files ending in `_table.tex`: the manuscript tables generated from these data.

The stored procedure identifiers `Pooled_urn`, `Center_urn` and `Minimization`
are retained for compatibility. Their displayed names are unstratified urn,
stratified urn and covariate-adaptive randomization.

Bias is the average estimation error. Empirical standard error is the standard
deviation of estimates across trials. Coverage is the proportion of confidence
intervals containing the true effect. Rejection under a zero effect estimates
the type I error rate. Rejection under the alternative is interpreted as power
when type I error is appropriately controlled.

MCSEs are calculated across independent replicates. Differences between
procedures use paired replicate differences because outcome errors are shared
within replicates. Intervals describe simulation uncertainty for the selected
setting. They do not measure sensitivity to other design choices.

## License and AI Assistance

The original tutorial software is available under the [MIT license](../LICENSE).
Third party dependencies retain their respective licenses.
OpenAI Codex assisted with development and debugging of the simulation and
verification code. The scripts include checks against standard R regression
fits, direct recomputation of summaries and exact allocation benchmarks.
Scientific interpretation remains the authors' responsibility.
