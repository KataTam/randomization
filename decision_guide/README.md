# Randomization Decision Guide

The guide in *Choosing and Evaluating Randomization Procedures: A Tutorial*
is drawn in native LaTeX/TikZ. Its fonts and wording are shared with the
manuscript figure.

- `rand_decision_tree.pdf`: vector figure.
- `rand_decision_tree.tex`: the guide content.
- `rand_decision_tree_figure.tex`: standalone export wrapper.

From this directory:

```sh
pdflatex -jobname=rand_decision_tree rand_decision_tree_figure.tex
```

The export uses the `standalone`, `lmodern`, `array` and `tikz` packages.
The guide is adapted from the evaluation principles in
[Berger et al. (2021)](https://doi.org/10.1186/s12874-021-01303-z), with
extensions for adaptive procedures and within-person and cluster designs.
Candidate procedures, settings, and planned analyses are jointly evaluated
across plausible recruitment and outcome scenarios against prespecified
statistical and operational requirements. The final assessment includes bias,
confidence interval coverage, type I error, precision or power, and recruitment
safeguards. Cluster designs include covariate-adaptive allocation among the
candidate procedures.

OpenAI Codex assisted with the LaTeX figure code. The original software is
distributed under the [MIT license](../LICENSE).
