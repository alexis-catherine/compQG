# Heritabilities and genetic correlations of a compositional model

The main results of a
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
fit: posterior median, highest posterior density interval and effective
sample size for every summary from
[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md).
None of them depend on the ilr basis, except the coordinate summaries
you can ask for with `coords = TRUE`.

## Usage

``` r
compQG(fit, prob = 0.95, ...)
```

## Arguments

- fit:

  A `comp_animal` object.

- prob:

  Probability mass of the credible interval.

- ...:

  Passed to
  [`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md),
  for example `seed`, `fixed_variance`, `prop_method`, `n_mc`, `coords`
  or `logratios`.

## Value

A data frame of class `compQG_summary`, one row per summary, with
columns:

- `parameter`: the summary's name (see below);

- `estimate`: posterior median;

- `lower`, `upper`: highest posterior density interval with mass `prob`;

- `ess`: effective sample size of the summary's posterior draws.
  `compQG()` warns when any is below 400.

Attributes: `prob`, `seed` (the Monte Carlo seed, so `seed = ` gives the
same numbers again), `prop_method`, `fixed_variance`, and for random
regression fits `ages` and `age_counts`.

Parameter names. Always: `h2_min` and `h2_max` (least and most heritable
log-contrast), `gmax_share` and `gmax[part]` (leading genetic axis and
its clr loadings), `h2_logratio[a/b]` (heritability of log(a / b)),
`VA_logratio[a/b]` (its additive genetic variance, which is
mean-standardised because log-ratios are on the log scale, so it is an
evolvability), `h2_prop[part]`, `CVA_prop[part]` (coefficient of
additive genetic variation of the proportion, in percent) and
`rG_prop[a/b]` (genetic correlation on the proportion scale). Depending
on the model: `R2_fixed_logratio[a/b]` (covariates),
`prop_<effect>_logratio[a/b]` (random effects, `repeated`, `maternal`),
`h2_total_logratio[a/b]` (`maternal`), `rep_logratio[a/b]`,
`rep_prop[part]` and `rep_coord[...]` (repeatability, with `repeated`),
group prefixes `F:` and `rG_F_M[a/b]` (`by`), age prefixes `age=t:` and
`rG_age=s_age=t[a/b]` (`age`), `h2_trait[x]`, `R2_genetic[x]`,
`rG_prop_trait[x ~ part]`, `rG_logratio_trait[x ~ a/b]` and
`rG_traits[x ~ y]` (`traits`), `h2_obs_trait[x]` and `mean_obs_trait[x]`
(`observed = TRUE`), `rG_logratio[... ~ ...]` (`logratios`), and
`h2_coord[...]`, `rG_coord[... ~ ...]` (`coords = TRUE`).
[`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md)
explains each.

## Details

The result prints in sections, each under a line that says what its rows
mean. It is a data frame with one row per summary, for your own tables
and plots.

For MCMCglmm's own summary of the model on the ilr scale (DIC, variance
components, fixed effects), use `summary(fit)`.

## See also

[`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md),
which explains every row.

Other results:
[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md),
[`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md),
[`plot.comp_animal()`](https://alexisgarretson.com/compQG/reference/plot.comp_animal.md),
[`summary.comp_animal()`](https://alexisgarretson.com/compQG/reference/summary.comp_animal.md),
[`tidy.comp_animal()`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)

## Examples

``` r
# A deliberately tiny chain, so the example runs in seconds; see
# vignette("priors-convergence") for chain lengths to use in practice.
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.15,
                                        d = 0.05)))
fit <- fit_comp_animal(dat, parts = c("a", "b", "c", "d"),
                       pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
s <- compQG(fit, seed = 1, prop_method = "delta")
s
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Range of h2 over all log-contrasts
#>  parameter estimate    lower upper  ess
#>     h2_min    0.113 4.73e-05 0.261 27.8
#>     h2_max    0.521 3.31e-01 0.689 74.6
#> 
#> Leading genetic axis: share of genetic variance, clr loadings
#>   parameter estimate  lower  upper   ess
#>  gmax_share   0.5572  0.444 0.7543  48.4
#>     gmax[a]   0.0127 -0.743 0.8538  76.6
#>     gmax[b]  -0.5600 -0.865 0.0862 114.7
#>     gmax[c]  -0.0252 -0.842 0.6215  72.9
#>     gmax[d]   0.5945 -0.149 0.8660  39.0
#> 
#> Heritability of log-ratios
#>         parameter estimate    lower upper  ess
#>  h2_logratio[a/b]    0.430 2.21e-01 0.619 45.4
#>  h2_logratio[a/c]    0.286 1.43e-01 0.498 31.8
#>  h2_logratio[a/d]    0.303 1.25e-01 0.500 31.9
#>  h2_logratio[b/c]    0.260 7.81e-02 0.481 31.6
#>  h2_logratio[b/d]    0.356 1.35e-01 0.573 51.7
#>  h2_logratio[c/d]    0.188 4.88e-05 0.395 47.8
#> 
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>         parameter estimate    lower  upper  ess
#>  VA_logratio[a/b]    0.324 1.49e-01  0.534 55.0
#>  VA_logratio[a/c]    0.275 1.11e-01  0.507 31.7
#>  VA_logratio[a/d]    0.313 8.53e-02  0.533 35.6
#>  VA_logratio[b/c]    0.254 8.79e-02  0.546 42.4
#>  VA_logratio[b/d]    0.417 1.31e-01  0.746 37.7
#>  VA_logratio[c/d]    0.249 6.93e-05  0.581 57.4
#>       CVA_prop[a]   24.062 1.85e+01 33.376 67.6
#>       CVA_prop[b]   35.513 2.54e+01 46.471 65.8
#>       CVA_prop[c]   35.034 2.00e+01 50.410 20.2
#>       CVA_prop[d]   47.533 2.69e+01 65.211 24.0
#> 
#> Heritability of proportions
#>   parameter estimate  lower upper  ess
#>  h2_prop[a]    0.416 0.2362 0.600 57.3
#>  h2_prop[b]    0.412 0.2280 0.637 46.2
#>  h2_prop[c]    0.220 0.0829 0.434 20.8
#>  h2_prop[d]    0.286 0.1026 0.473 26.4
#> 
#> Genetic correlations of proportions (shaped by the unit sum)
#>     parameter estimate  lower   upper  ess
#>  rG_prop[a/b]  -0.8404 -0.953 -0.6900 44.8
#>  rG_prop[a/c]  -0.5066 -0.749 -0.0496 68.5
#>  rG_prop[a/d]  -0.1470 -0.602  0.3187 64.2
#>  rG_prop[b/c]  -0.0257 -0.505  0.5102 59.9
#>  rG_prop[b/d]  -0.1813 -0.665  0.2025 66.8
#>  rG_prop[c/d]   0.3643 -0.290  0.9997 41.2
#> 
#> Some effective sample sizes are below 400.
s[grepl("^h2_prop", s$parameter), ]      # it is a data frame
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Heritability of proportions
#>   parameter estimate  lower upper  ess
#>  h2_prop[a]    0.416 0.2362 0.600 57.3
#>  h2_prop[b]    0.412 0.2280 0.637 46.2
#>  h2_prop[c]    0.220 0.0829 0.434 20.8
#>  h2_prop[d]    0.286 0.1026 0.473 26.4
#> 
#> Some effective sample sizes are below 400.

# Genetic correlations between log-ratios you name, free of the unit sum
compQG(fit, seed = 1, prop_method = "delta",
       logratios = c("a/d", "b/d", "c/d"))
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Range of h2 over all log-contrasts
#>  parameter estimate    lower upper  ess
#>     h2_min    0.113 4.73e-05 0.261 27.8
#>     h2_max    0.521 3.31e-01 0.689 74.6
#> 
#> Leading genetic axis: share of genetic variance, clr loadings
#>   parameter estimate  lower  upper   ess
#>  gmax_share   0.5572  0.444 0.7543  48.4
#>     gmax[a]   0.0127 -0.743 0.8538  76.6
#>     gmax[b]  -0.5600 -0.865 0.0862 114.7
#>     gmax[c]  -0.0252 -0.842 0.6215  72.9
#>     gmax[d]   0.5945 -0.149 0.8660  39.0
#> 
#> Heritability of log-ratios
#>         parameter estimate    lower upper  ess
#>  h2_logratio[a/b]    0.430 2.21e-01 0.619 45.4
#>  h2_logratio[a/c]    0.286 1.43e-01 0.498 31.8
#>  h2_logratio[a/d]    0.303 1.25e-01 0.500 31.9
#>  h2_logratio[b/c]    0.260 7.81e-02 0.481 31.6
#>  h2_logratio[b/d]    0.356 1.35e-01 0.573 51.7
#>  h2_logratio[c/d]    0.188 4.88e-05 0.395 47.8
#> 
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>         parameter estimate    lower  upper  ess
#>  VA_logratio[a/b]    0.324 1.49e-01  0.534 55.0
#>  VA_logratio[a/c]    0.275 1.11e-01  0.507 31.7
#>  VA_logratio[a/d]    0.313 8.53e-02  0.533 35.6
#>  VA_logratio[b/c]    0.254 8.79e-02  0.546 42.4
#>  VA_logratio[b/d]    0.417 1.31e-01  0.746 37.7
#>  VA_logratio[c/d]    0.249 6.93e-05  0.581 57.4
#>       CVA_prop[a]   24.062 1.85e+01 33.376 67.6
#>       CVA_prop[b]   35.513 2.54e+01 46.471 65.8
#>       CVA_prop[c]   35.034 2.00e+01 50.410 20.2
#>       CVA_prop[d]   47.533 2.69e+01 65.211 24.0
#> 
#> Heritability of proportions
#>   parameter estimate  lower upper  ess
#>  h2_prop[a]    0.416 0.2362 0.600 57.3
#>  h2_prop[b]    0.412 0.2280 0.637 46.2
#>  h2_prop[c]    0.220 0.0829 0.434 20.8
#>  h2_prop[d]    0.286 0.1026 0.473 26.4
#> 
#> Genetic correlations of proportions (shaped by the unit sum)
#>     parameter estimate  lower   upper  ess
#>  rG_prop[a/b]  -0.8404 -0.953 -0.6900 44.8
#>  rG_prop[a/c]  -0.5066 -0.749 -0.0496 68.5
#>  rG_prop[a/d]  -0.1470 -0.602  0.3187 64.2
#>  rG_prop[b/c]  -0.0257 -0.505  0.5102 59.9
#>  rG_prop[b/d]  -0.1813 -0.665  0.2025 66.8
#>  rG_prop[c/d]   0.3643 -0.290  0.9997 41.2
#> 
#> Named log-ratios
#>               parameter estimate   lower upper  ess
#>  rG_logratio[a/d ~ b/d]    0.553  0.2128 0.814 41.4
#>  rG_logratio[a/d ~ c/d]    0.549 -0.1189 0.847 26.2
#>  rG_logratio[b/d ~ c/d]    0.675 -0.0265 0.928 26.5
#> 
#> Some effective sample sizes are below 400.
```
