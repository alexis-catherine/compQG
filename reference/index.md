# Package index

## Fit a model

Fit a multivariate animal model to the ilr coordinates of a composition,
with optional covariates, random effects, groups, maternal effects,
repeated records, random regression and outside traits.

- [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
  : Fit a compositional animal model
- [`comp_age_models()`](https://alexisgarretson.com/compQG/reference/comp_age_models.md)
  : Compare random regression models of different degree

## Results

Heritabilities, repeatabilities and genetic correlations of parts and
log-ratios, on the log-ratio and proportion scales.

- [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) :
  Heritabilities and genetic correlations of a compositional model
- [`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md)
  : Posterior distribution of compositional genetic summaries
- [`summary(`*`<comp_animal>`*`)`](https://alexisgarretson.com/compQG/reference/summary.comp_animal.md)
  : MCMCglmm summary of a compositional animal model
- [`plot(`*`<compQG_summary>`*`)`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md)
  : Plot heritabilities, genetic correlations and g_max
- [`plot(`*`<comp_animal>`*`)`](https://alexisgarretson.com/compQG/reference/plot.comp_animal.md)
  : Plot a compositional animal model
- [`tidy(`*`<comp_animal>`*`)`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)
  [`tidy(`*`<compQG_summary>`*`)`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)
  : Tidy a compositional animal model

## Convergence and priors

Check the chain and the influence of the prior.

- [`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
  : Convergence diagnostics for a fitted model
- [`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md)
  : Gelman-Rubin convergence check with several chains
- [`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
  : Compare each summary's prior with its posterior
- [`plot(`*`<comp_prior_check>`*`)`](https://alexisgarretson.com/compQG/reference/plot.comp_prior_check.md)
  : Plot prior against posterior
- [`comp_prior_sensitivity()`](https://alexisgarretson.com/compQG/reference/comp_prior_sensitivity.md)
  : Prior sensitivity: refit with the other prior and compare

## Compositions and bases

Log-ratio transforms, bases, zero replacement and the map from the ilr
scale to the proportion scale.

- [`comp_ilr()`](https://alexisgarretson.com/compQG/reference/comp_ilr.md)
  [`comp_ilr_inv()`](https://alexisgarretson.com/compQG/reference/comp_ilr.md)
  : Isometric log-ratio transform and its inverse
- [`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md)
  : Orthonormal ilr basis
- [`comp_sbp_basis()`](https://alexisgarretson.com/compQG/reference/comp_sbp_basis.md)
  : Balance basis from a sequential binary partition
- [`comp_replace_zeros()`](https://alexisgarretson.com/compQG/reference/comp_replace_zeros.md)
  : Replace zeros in a composition
- [`comp_to_proportion()`](https://alexisgarretson.com/compQG/reference/comp_to_proportion.md)
  : Genetic parameters on the proportion scale

## Simulation

Simulate pedigrees and data with known genetic parameters.

- [`simulate_pedigree()`](https://alexisgarretson.com/compQG/reference/simulate_pedigree.md)
  : Simulate a pedigree
- [`comp_params()`](https://alexisgarretson.com/compQG/reference/comp_params.md)
  : True genetic parameters for a simulated composition
- [`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md)
  : Simulate compositional phenotypes on a pedigree
- [`simulate_trait()`](https://alexisgarretson.com/compQG/reference/simulate_trait.md)
  : Simulate an outside trait that shares genetics with a composition

## Package

- [`compQG-package`](https://alexisgarretson.com/compQG/reference/compQG-package.md)
  : compQG: quantitative genetics of compositional traits
