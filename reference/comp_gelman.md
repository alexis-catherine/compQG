# Gelman-Rubin convergence check with several chains

Runs extra chains of the model from dispersed starting values and
computes the Gelman-Rubin statistic (R-hat) for the model parameters and
every
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
summary (Gelman and Rubin 1992).

## Usage

``` r
comp_gelman(
  fit,
  chains = 4,
  cores = getOption("mc.cores", 2L),
  rhat_max = 1.1,
  seed = NULL,
  disperse = 5
)
```

## Arguments

- fit:

  A `comp_animal` fit. It counts as the first chain.

- chains:

  Total number of chains, including `fit`.

- cores:

  Number of chains to run at once. Defaults to the `mc.cores` option, or
  2 if that is not set.

- rhat_max:

  R-hat values above this are flagged.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result as
  `seed`. The session's random numbers are not changed.

- disperse:

  Spread of the starting variances of the extra chains.

## Value

An object of class `comp_gelman`: a list with `psrf` (a data frame of
point estimates and upper confidence limits for every parameter, by
`level`: `"model"` or `"summary"`), the `verdict`, the `fits` (one per
chain), and `pooled`, a fit with every chain's draws.

## Details

Each extra chain starts from the first chain's posterior mean covariance
matrices, with variances scaled by a random factor between
`1 / disperse` and `disperse` and correlations moved halfway toward a
random matrix. The chains are pooled into one fit, `pooled`, which
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) and
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
accept; they treat each chain separately where it matters. Chains run in
forked processes, so one at a time on Windows.

## References

Gelman A, Rubin DB (1992). Inference from iterative simulation using
multiple sequences. Statistical Science 7:457-472.
[doi:10.1214/ss/1177011136](https://doi.org/10.1214/ss/1177011136)

## See also

[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md).

Other convergence and prior checks:
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md),
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md),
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
g <- comp_gelman(fit, chains = 2, cores = 1)
g
#> Gelman-Rubin check with 2 chains (seed 1500598340)
#> 
#>  level   max_psrf worst                  n_above threshold status
#>  model   1.072    traitz2:traitz1.animal 0       1.1       ok    
#>  summary 1.114    rG_prop[p1/p2]         1       1.1       CHECK 
#> 
#> Above 1.1 (largest first):
#>    level      parameter psrf upper
#>  summary rG_prop[p1/p2] 1.11  1.42
compQG(g$pooled, n_mc = 200)
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Range of h2 over all log-contrasts
#>  parameter estimate    lower upper ess
#>     h2_min   0.0867 8.63e-06 0.241 120
#>     h2_max   0.5198 3.22e-01 0.718 228
#> 
#> Leading genetic axis: share of genetic variance, clr loadings
#>   parameter estimate  lower upper ess
#>  gmax_share   0.5645  0.427 0.737 258
#>    gmax[p1]  -0.0756 -0.866 0.763 309
#>    gmax[p2]   0.5379 -0.163 0.866 312
#>    gmax[p3]   0.0673 -0.530 0.660 313
#>    gmax[p4]  -0.5843 -0.865 0.249 275
#> 
#> Heritability of log-ratios
#>           parameter estimate    lower upper ess
#>  h2_logratio[p1/p2]    0.450 2.13e-01 0.684 189
#>  h2_logratio[p1/p3]    0.264 1.02e-01 0.463 143
#>  h2_logratio[p1/p4]    0.325 1.52e-01 0.510 195
#>  h2_logratio[p2/p3]    0.224 2.93e-02 0.440 122
#>  h2_logratio[p2/p4]    0.335 1.32e-01 0.566 192
#>  h2_logratio[p3/p4]    0.174 2.12e-05 0.374 213
#> 
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>           parameter estimate    lower  upper ess
#>  VA_logratio[p1/p2]    0.347 1.45e-01  0.598 162
#>  VA_logratio[p1/p3]    0.252 9.26e-02  0.485 147
#>  VA_logratio[p1/p4]    0.340 1.43e-01  0.580 227
#>  VA_logratio[p2/p3]    0.220 2.38e-02  0.464 145
#>  VA_logratio[p2/p4]    0.395 1.37e-01  0.736 223
#>  VA_logratio[p3/p4]    0.237 2.64e-05  0.560 237
#>        CVA_prop[p1]   24.968 1.72e+01 32.625 232
#>        CVA_prop[p2]   30.414 1.98e+01 41.980 156
#>        CVA_prop[p3]   25.534 1.52e+01 37.946 104
#>        CVA_prop[p4]   43.783 2.57e+01 61.039 195
#> 
#> Heritability of proportions
#>    parameter estimate  lower upper ess
#>  h2_prop[p1]    0.402 0.1819 0.621 234
#>  h2_prop[p2]    0.370 0.1323 0.635 213
#>  h2_prop[p3]    0.163 0.0481 0.346 119
#>  h2_prop[p4]    0.213 0.0528 0.374 255
#> 
#> Genetic correlations of proportions (shaped by the unit sum)
#>       parameter estimate  lower   upper ess
#>  rG_prop[p1/p2]  -0.7818 -0.943 -0.5338 148
#>  rG_prop[p1/p3]  -0.5243 -0.927 -0.0493 104
#>  rG_prop[p1/p4]  -0.2007 -0.672  0.2430 178
#>  rG_prop[p2/p3]  -0.0964 -0.632  0.5991 132
#>  rG_prop[p2/p4]  -0.2069 -0.661  0.3208 175
#>  rG_prop[p3/p4]   0.2431 -0.336  0.9999 208
#> 
#> Monte Carlo seed: 1500598340
#> Some effective sample sizes are below 400.
# }
```
