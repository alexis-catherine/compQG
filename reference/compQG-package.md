# compQG: quantitative genetics of compositional traits

Fit multivariate animal models to compositional traits on the isometric
log-ratio (ilr) scale and report genetic parameters on scales that do
not depend on the choice of ilr basis.

## Details

A composition here is any set of non-negative parts of a whole, with one
row per record: proportions, percentages, or counts whose totals differ
between individuals. Only the ratios between parts carry information, so
every function first rescales ("closes") each row to sum to 1. When it
has to rescale, it warns and reports the range of the row sums, so that
a part left out by mistake does not go unnoticed.

A typical workflow:

1.  Check and prepare the composition:
    [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html)
    if there are zeros.

2.  Fit the model:
    [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md).

3.  Summarise it:
    [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
    for heritabilities and genetic correlations,
    [`summary()`](https://rdrr.io/r/base/summary.html) for the MCMCglmm
    model on the ilr scale, or
    [`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md)
    for the full posterior of each summary.

[`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md)
generates data with known parameters, for examples, tests and power
checks.
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.html),
[`comp_ilr_inv()`](https://alexisgarretson.com/compcore/reference/comp_ilr.html)
and
[`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html)
give direct access to the transforms.

## Articles

Each is installed as a vignette and is also on the package website.

- [`vignette("compQG")`](https://alexisgarretson.com/compQG/articles/compQG.md):
  get started, a complete analysis in five steps.

- [`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html):
  closure, log-ratios, ilr coordinates, bases and zeros.

- [`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md):
  every row of
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
  the log-ratio and proportion scales, plots and tidy output.

- [`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md):
  balances from a sequential binary partition, and their heritabilities.

- [`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md):
  priors, diagnostics, how long to run and what to report.

- [`vignette("model-extensions")`](https://alexisgarretson.com/compQG/articles/model-extensions.md):
  covariates, random effects, sexes and maternal effects.

- [`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md):
  repeatability, and random regression on age.

- [`vignette("outside-traits")`](https://alexisgarretson.com/compQG/articles/outside-traits.md):
  joint models with continuous, count and binary traits.

- [`vignette("case-study")`](https://alexisgarretson.com/compQG/articles/case-study.md):
  milk composition from raw data to results.

- [`vignette("troubleshooting")`](https://alexisgarretson.com/compQG/articles/troubleshooting.md):
  errors, warnings and what to do.

## See also

Useful links:

- <https://alexisgarretson.com/compQG/>

- <https://github.com/alexis-catherine/compQG>

- Report bugs at <https://github.com/alexis-catherine/compQG/issues>

## Author

**Maintainer**: Alexis Garretson <alexis.garretson@genetics.utah.edu>
([ORCID](https://orcid.org/0000-0002-7260-0131))

Authors:

- Alexis Garretson <alexis.garretson@genetics.utah.edu>
  ([ORCID](https://orcid.org/0000-0002-7260-0131))

- Aaron Quinlan ([ORCID](https://orcid.org/0000-0003-1756-0859))
  \[contributor\]
