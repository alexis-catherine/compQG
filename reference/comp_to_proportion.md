# Genetic parameters on the proportion scale

Maps ilr-scale covariance matrices to heritabilities and genetic
correlations of the proportions themselves.

## Usage

``` r
comp_to_proportion(
  mu,
  VA,
  VR,
  basis,
  method = c("exact", "delta"),
  n_mc = 1e+05,
  fixed_variance = c("exclude", "include")
)
```

## Arguments

- mu:

  Mean on the ilr scale: a vector of length `D-1`, or a matrix with
  `D-1` columns and one row per individual.

- VA, VR:

  Additive genetic and residual covariance matrices on the ilr scale.
  Add any other random-effect variances to `VR`.

- basis:

  The basis that `mu`, `VA` and `VR` are expressed in.

- method:

  `"exact"` or `"delta"`.

- n_mc:

  Monte Carlo sample size for `"exact"`.

- fixed_variance:

  `"exclude"` or `"include"`; see Details.

## Value

A list with `VA` and `VP` (proportion-scale covariance matrices), `h2`,
`rG`, and `mean` (mean composition).

## Details

- `"exact"`: `V_A,y = E[J] V_A,z E[J]'`, where `J` is the Jacobian of
  the inverse ilr transform and the expectation is over the phenotypic
  distribution, by Monte Carlo. `V_P,y` is the variance of the
  proportions around their expected value given the fixed effects.

- `"delta"`: the Jacobian evaluated at the centre only. Fast, but can be
  far off for rare parts or large variances.

Both are invariant to the choice of ilr basis.

When the model has fixed effects, give `mu` as a matrix with one row per
individual. The `"exact"` method then averages over those rows, that is,
over the covariate values in the data, and `"delta"` uses their mean.
`fixed_variance` decides whether variance explained by the fixed effects
counts as phenotypic variance. `"exclude"` (default) gives the
conditional heritability, `V_A / (V_A + V_R)`, the usual MCMCglmm
convention. `"include"` adds the variance of the fixed-effect
predictions across records to the denominator, giving the share of all
phenotypic variance in the data that is additive genetic. The two agree
when there are no covariates.

`"exact"` uses random numbers. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for a result
you can reproduce.

## See also

Other composition tools:
[`comp_ilr()`](https://alexisgarretson.com/compQG/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compQG/reference/comp_replace_zeros.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compQG/reference/comp_sbp_basis.md)

## Examples

``` r
tp <- comp_params(c(0.5, 0.3, 0.195, 0.005), var_amount = 1)
set.seed(1)
comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "exact")$h2
#>         p1         p2         p3         p4 
#> 0.35210684 0.32927972 0.24640592 0.08298026 
comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")$h2
#>        p1        p2        p3        p4 
#> 0.3829634 0.3639446 0.2839895 0.1829225 

# From a fitted model: plug in the posterior means. compQG() does this
# for every posterior draw instead, which also gives intervals.
# \donttest{
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
k <- ncol(fit$basis)                       # number of ilr coordinates
V <- colMeans(fit$model$VCV)               # k * k genetic, then k * k residual
VA <- matrix(V[seq_len(k^2)], k, k)
VR <- matrix(V[k^2 + seq_len(k^2)], k, k)
mu <- colMeans(fit$model$Sol[, seq_len(k)])  # the k intercepts
comp_to_proportion(mu, VA, VR, fit$basis)$h2
#>        p1        p2        p3        p4 
#> 0.4060529 0.3822673 0.1921414 0.2160337 
# }
```
