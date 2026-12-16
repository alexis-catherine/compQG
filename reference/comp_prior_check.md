# Compare each summary's prior with its posterior

Draws the variance components from the model's prior, computes the
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
summaries from them, and compares each summary's prior and posterior
intervals. A posterior nearly as wide as its prior means the data say
little about that summary. Fixed effects are held at their posterior
means.

## Usage

``` r
comp_prior_check(fit, n_draws = 1000, seed = NULL, width_max = 0.5, ...)
```

## Arguments

- fit:

  A `comp_animal` fit.

- n_draws:

  Number of prior draws.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result as
  `seed`. The session's random numbers are not changed.

- width_max:

  Summaries whose 95% posterior interval is wider than this fraction of
  their 95% prior interval are flagged.

- ...:

  Passed to
  [`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md)
  for both prior and posterior, for example `ages`, `coords` or
  `logratios`. `prop_method` defaults to `"delta"` here, for speed.

## Value

An object of class `comp_prior_check`: a list with `table` (one row per
summary: prior and posterior medians and 95% intervals, the ratio of
their widths, and a flag), and the `prior` and `posterior` draws. Print
it for the flagged rows, plot it to overlay the two distributions.

## See also

[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md).

Other convergence and prior checks:
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md),
[`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md),
[`comp_prior_sensitivity()`](https://alexisgarretson.com/compQG/reference/comp_prior_sensitivity.md),
[`plot.comp_prior_check()`](https://alexisgarretson.com/compQG/reference/plot.comp_prior_check.md)

## Examples

``` r
# \donttest{
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
pc <- comp_prior_check(fit, n_draws = 500)
pc
#> Prior against posterior: medians and 95% intervals
#> width_ratio: posterior over prior interval width; flagged above 0.5.
#> 
#> 12 of 33 summaries flagged.
#>           parameter prior_median prior_lower prior_upper post_median post_lower
#>              h2_min       0.0172    3.65e-05       0.382     0.09125    0.00514
#>              h2_max       0.8815    2.48e-01       0.994     0.52024    0.30858
#>          gmax_share       0.9079    5.60e-01       0.998     0.55972    0.41289
#>  h2_logratio[p1/p2]       0.4492    5.64e-03       0.969     0.44094    0.19476
#>            gmax[p1]       0.0360   -8.29e-01       0.864     0.06164   -0.80751
#>            gmax[p2]      -0.1271   -8.48e-01       0.822     0.51672   -0.40548
#>            gmax[p3]      -0.4170   -8.28e-01       0.422     0.00717   -0.58543
#>            gmax[p4]       0.4014   -4.25e-01       0.830    -0.59007   -0.85577
#>         h2_prop[p2]       0.4523    6.47e-03       0.961     0.40371    0.13389
#>      rG_prop[p2/p3]      -0.3218   -9.96e-01       0.985    -0.09841   -0.59232
#>      rG_prop[p2/p4]       0.0161   -9.89e-01       0.989    -0.14801   -0.62700
#>      rG_prop[p3/p4]       0.4031   -9.95e-01       1.000     0.31189   -0.30164
#>  post_upper width_ratio
#>       0.276       0.710
#>       0.718       0.548
#>       0.734       0.735
#>       0.686       0.510
#>       0.847       0.977
#>       0.853       0.754
#>       0.686       1.017
#>       0.206       0.846
#>       0.670       0.561
#>       0.601       0.602
#>       0.376       0.507
#>       0.949       0.627
#> 
#> Seed: 1500598340
plot(pc)

# }
```
