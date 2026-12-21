# compQG

`compQG` estimates heritabilities, repeatabilities and genetic
correlations of compositional traits, such as white blood cell
differentials, milk composition or microbiome relative abundances.

Proportions are constrained to sum to one, so analysing them one at a
time gives correlations that are forced by the constraint and results
that change when a part is added or dropped. `compQG` maps the parts to
isometric log-ratio (ilr) coordinates, fits a multivariate animal model
with [MCMCglmm](https://CRAN.R-project.org/package=MCMCglmm), and
reports every result on two scales that do not depend on how the
coordinates were chosen:

- log-ratios, such as the heritability of log(neutrophils /
  lymphocytes);
- proportions, such as the heritability of the neutrophil share itself.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("alexis-catherine/compQG")
```

## Example

``` r

library(compQG)

# Simulated data: a pedigree and a four-part composition with known
# genetic parameters.
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
truth <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                     h2 = 0.3, structure = "pleio")
dat <- simulate_comp(ped, truth)

fit <- fit_comp_animal(dat, parts = c("neut", "lymph", "mono", "eos"),
                       pedigree = ped)
comp_diagnostics(fit)          # convergence verdict
s <- compQG(fit)               # heritabilities and genetic correlations
s
plot(s, sections = c("logratio", "h2_prop", "rG_prop"))
```

![Forest plot of log-ratio heritabilities, proportion heritabilities and
genetic correlations between
proportions](reference/figures/README-forest.png)

## Features

Besides pairwise log-ratio heritabilities,
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports the range of heritability over all log-contrasts, the leading
genetic axis, proportion-scale heritabilities and genetic correlations,
and closure-free genetic correlations between log-ratios or balances of
a partition you choose. Models can include covariates, extra random
effects, separate genetics per sex, maternal genetic effects, repeated
records (with repeatabilities) and random regression on age, and can be
fitted jointly with Gaussian, Poisson or binary traits, with
observed-scale results via
[QGglmm](https://CRAN.R-project.org/package=QGglmm). Convergence and the
prior are checked with
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md),
[`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md),
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
and
[`comp_prior_sensitivity()`](https://alexisgarretson.com/compQG/reference/comp_prior_sensitivity.md),
and
[`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md)
simulates data with known parameters.

## Documentation

The [package website](https://alexisgarretson.com/compQG/) has the
reference manual and these articles, which are also installed as
vignettes (`browseVignettes("compQG")`):

| Article | Covers |
|----|----|
| [Get started](https://alexisgarretson.com/compQG/articles/compQG.html) | a complete analysis in five steps |
| [Compositional data](https://alexisgarretson.com/compcore/articles/compositional-primer.html) | closure, log-ratios, ilr coordinates and bases |
| [Reading the output](https://alexisgarretson.com/compQG/articles/reading-output.html) | every row of [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md), the two scales, plots |
| [Custom bases](https://alexisgarretson.com/compQG/articles/custom-bases.html) | balances you choose, and their heritabilities |
| [Priors and convergence](https://alexisgarretson.com/compQG/articles/priors-convergence.html) | priors, diagnostics, how long to run, what to report |
| [Model extensions](https://alexisgarretson.com/compQG/articles/model-extensions.html) | covariates, random effects, sexes, maternal effects |
| [Repeated measures](https://alexisgarretson.com/compQG/articles/repeated-measures.html) | repeatability, and random regression on age |
| [Outside traits](https://alexisgarretson.com/compQG/articles/outside-traits.html) | joint models with continuous, count and binary traits |
| [Case study](https://alexisgarretson.com/compQG/articles/case-study.html) | milk composition from raw data to a results paragraph |
| [Troubleshooting](https://alexisgarretson.com/compQG/articles/troubleshooting.html) | every error and warning, and what to do |

## Possible future additions

Not yet built; suggestions and use cases are welcome in the issues.

- Observed-scale results for ordinal outside traits with three or more
  categories, via `QGglmm::QGmvparams(model = "ordinal")`.
- An inbreeding option that adds each individual’s pedigree inbreeding
  coefficient as a covariate.
- A test for the presence of genetic variance by comparing DIC with and
  without the animal term (DIC is unreliable for these models, so
  intervals and
  [`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
  are preferred for now).
- Random regression combined with `by` (separate curves per sex) or with
  outside `traits`.
- The direct-maternal genetic covariance, which MCMCglmm cannot estimate
  for several responses at once; a univariate check per log-ratio is
  possible meanwhile.
- An option to count fixed-effect variance in V_P for models with `by`.
- A naive per-percentage analysis for comparison with the log-ratio
  results.
- A faster back end (for example BLUPF90) for very large data sets.
- A SummarizedExperiment interface for microbiome data.

## Related packages

Sibling packages: [compcore](https://alexisgarretson.com/compcore/) (the
shared log-ratio transforms, zero replacement and summaries that compQG
re-exports), [qtl2comp](https://alexisgarretson.com/qtl2comp/) (QTL
mapping of compositions with R/qtl2) and
[rrQG](https://alexisgarretson.com/rrQG/) (random regression for
non-compositional traits).

## Citation

`citation("compQG")` gives the reference to cite. Please also cite
MCMCglmm (`citation("MCMCglmm")`), and QGglmm when you report
observed-scale results.

## Getting help

Report bugs and ask questions at
<https://github.com/alexis-catherine/compQG/issues>, with a small
reproducible example
([`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md)
makes one quickly).
