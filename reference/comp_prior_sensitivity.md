# Prior sensitivity: refit with the other prior and compare

Refits the model with another prior (`"iw"` if the fit used `"px"`,
otherwise `"px"`) and compares every
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
summary. Summaries whose median moves by more than `shift_max` of their
interval width are flagged.
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
compares prior and posterior instead.

## Usage

``` r
comp_prior_sensitivity(fit, shift_max = 0.25, seed = NULL, ...)
```

## Arguments

- fit:

  A `comp_animal` fit.

- shift_max:

  Flag summaries whose posterior median moves by more than this fraction
  of the width of the original credible interval.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result as
  `seed`. The session's random numbers are not changed.

- ...:

  Passed to
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
  for both fits, for example `n_mc`, `coords` or `logratios`.

## Value

An object of class `comp_prior_sensitivity`: a list with the comparison
table (`table`), the `refit`, and the two
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
summaries. Printing it shows the flagged summaries first.

## See also

[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md).

Other convergence and prior checks:
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md),
[`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md),
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md),
[`plot.comp_prior_check()`](https://alexisgarretson.com/compQG/reference/plot.comp_prior_check.md)

## Examples

``` r
# \donttest{
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
comp_prior_sensitivity(fit, n_mc = 200)
#> Prior sensitivity: px (fitted) against iw (refit)
#> 3 of 33 summaries move by more than 0.25 of their interval width.
#> 
#> Flagged (largest moves first):
#>  parameter      px     iw   shift shift_rel
#>   gmax[p4] -0.5901  0.642  1.2319     1.282
#>   gmax[p2]  0.5167 -0.508 -1.0251    -0.889
#>     h2_min  0.0913  0.173  0.0817     0.323
#> 
#> Seed: 1500598340
# }
```
