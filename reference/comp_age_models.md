# Compare random regression models of different degree

Refits a random regression model
([`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
with `age`) for every combination of genetic and permanent-environment
polynomial degree, with and without residual matrices by age class, and
ranks the fits by DIC. All fits share the same fixed mean curve, of
degree `max(orders, permanent_orders)` unless the fit already has a
higher one, so their DIC values are comparable.

## Usage

``` r
comp_age_models(
  fit,
  orders = 0:2,
  permanent_orders = orders,
  residual = TRUE,
  age_breaks = fit$age$breaks,
  n_draws = 100,
  cores = 1,
  seed = NULL
)
```

## Arguments

- fit:

  A random regression fit from
  [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
  with `age`.

- orders:

  Genetic polynomial degrees to try (0 to 3). Degree 0 means no
  genotype-by-age interaction.

- permanent_orders:

  Permanent-environment degrees to try, for fits with `repeated = TRUE`.

- residual:

  Also refit with one residual matrix when the fit has `age_breaks`, and
  with residual matrices by age class when `age_breaks` is given here.

- age_breaks:

  Break points for the residual age classes. Default: those of `fit`.

- n_draws:

  Number of posterior draws used for each DIC.

- cores:

  Number of models to fit at once (forked processes, so one at a time on
  Windows).

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result as
  `seed`. The session's random numbers are not changed.

## Value

An object of class `comp_age_models`: a list with `table` (one row per
model, best first, with the degrees, residual structure, number of
covariance parameters, marginal DIC, pD and the difference from the
lowest DIC), `best` (the fit with the lowest DIC) and `fits` (all fits,
in the order of `table`).

## Details

The DIC here integrates out the random effects (the marginal likelihood,
as in REML-based comparisons), computed from `n_draws` posterior draws.
The DIC that MCMCglmm reports conditions on the random effects instead
and picks overly rich random regressions. Treat differences under about
5 as ties and prefer the simpler model, and check that a higher degree
changes the curves of `plot(compQG(fit), type = "age")` where there are
records, not just at the ends of the age range.

## See also

[`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md).

## Examples

``` r
# \donttest{
# A small example that runs in a few seconds. For real data, use more
# iterations and the default degrees.
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
dat <- simulate_comp(ped, comp_params(centre = c(0.5, 0.3, 0.2)),
                     n_records = 3, ages = 1:3, VA_slope = diag(0.1, 2))
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3"),
                       pedigree = ped, repeated = TRUE, age = "age",
                       nitt = 1000, burnin = 500, thin = 1)
cmp <- comp_age_models(fit, orders = 0:1, permanent_orders = 0)
cmp
#> Random regression models ranked by DIC (mean curve of degree 1)
#> 
#>  genetic permanent residual n_par    DIC   pD dDIC
#>        1         0      one    16 2442.9 15.4  0.0
#>        0         0      one     9 2507.3  9.1 64.4
#> 
#> Seed: 847447734
compQG(cmp$best, n_mc = 200)
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Range of h2 over all log-contrasts
#>     parameter estimate  lower upper   ess
#>  age=1:h2_min   0.2411 0.0970 0.401  30.3
#>  age=1:h2_max   0.4226 0.2274 0.549  46.5
#>  age=2:h2_min   0.0748 0.0175 0.138  44.5
#>  age=2:h2_max   0.2319 0.1412 0.332  75.7
#>  age=3:h2_min   0.2719 0.1593 0.414  37.6
#>  age=3:h2_max   0.4886 0.3771 0.607 133.7
#> 
#> Leading genetic axis: share of genetic variance, clr loadings
#>         parameter estimate  lower   upper   ess
#>  age=1:gmax_share   0.7258  0.568  0.9075  53.6
#>    age=1:gmax[p1]   0.0274 -0.447  0.6084  25.5
#>    age=1:gmax[p2]   0.6926  0.280  0.8165  27.0
#>    age=1:gmax[p3]  -0.7120 -0.816 -0.4968  59.6
#>  age=2:gmax_share   0.7712  0.599  0.9320  68.1
#>    age=2:gmax[p1]  -0.3153 -0.685  0.0666  48.9
#>    age=2:gmax[p2]   0.8045  0.672  0.8165  45.1
#>    age=2:gmax[p3]  -0.4946 -0.797 -0.1974  81.6
#>  age=3:gmax_share   0.6754  0.545  0.8177  49.3
#>    age=3:gmax[p1]  -0.3914 -0.816  0.1364  71.4
#>    age=3:gmax[p2]   0.7962  0.543  0.8165  66.1
#>    age=3:gmax[p3]  -0.4249 -0.816  0.0195 111.1
#> 
#> Heritability of log-ratios
#>                 parameter estimate  lower upper   ess
#>  age=1:h2_logratio[p1/p2]   0.3620 0.1134 0.505  21.9
#>  age=1:h2_logratio[p1/p3]   0.2878 0.1688 0.443  37.0
#>  age=1:h2_logratio[p2/p3]   0.3802 0.2082 0.520  58.6
#>  age=2:h2_logratio[p1/p2]   0.2065 0.1093 0.320  53.8
#>  age=2:h2_logratio[p1/p3]   0.0831 0.0258 0.167  27.3
#>  age=2:h2_logratio[p2/p3]   0.1645 0.0935 0.263 133.2
#>  age=3:h2_logratio[p1/p2]   0.4769 0.3619 0.608 108.0
#>  age=3:h2_logratio[p1/p3]   0.2957 0.1597 0.443  32.1
#>  age=3:h2_logratio[p2/p3]   0.3703 0.2418 0.496 110.5
#> 
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>                 parameter estimate   lower  upper   ess
#>  age=1:VA_logratio[p1/p2]    0.373  0.1020  0.637  28.6
#>  age=1:VA_logratio[p1/p3]    0.365  0.1958  0.658  37.9
#>  age=1:VA_logratio[p2/p3]    0.638  0.2960  1.050  60.0
#>        age=1:CVA_prop[p1]   22.539 12.7729 31.045  35.0
#>        age=1:CVA_prop[p2]   34.898 22.5080 45.444  23.6
#>        age=1:CVA_prop[p3]   39.886 29.8591 48.792  65.8
#>  age=2:VA_logratio[p1/p2]    0.173  0.0826  0.281  69.9
#>  age=2:VA_logratio[p1/p3]    0.084  0.0231  0.164  32.0
#>  age=2:VA_logratio[p2/p3]    0.207  0.1138  0.356 161.6
#>        age=2:CVA_prop[p1]   13.780  8.7670 18.898  83.0
#>        age=2:CVA_prop[p2]   24.583 18.6803 31.470  81.0
#>        age=2:CVA_prop[p3]   20.326 13.5958 28.549  31.3
#>  age=3:VA_logratio[p1/p2]    0.607  0.3748  0.898 105.1
#>  age=3:VA_logratio[p1/p3]    0.384  0.1669  0.656  34.4
#>  age=3:VA_logratio[p2/p3]    0.616  0.3473  0.946 109.0
#>        age=3:CVA_prop[p1]   26.244 20.0425 33.337 116.3
#>        age=3:CVA_prop[p2]   41.883 35.1767 52.020 123.5
#>        age=3:CVA_prop[p3]   37.746 26.9764 48.382  33.6
#> 
#> Variance shares of other random effects
#>                             parameter estimate    lower  upper  ess
#>  age=1:prop_permanent_logratio[p1/p2]  0.02722 4.63e-05 0.0914 33.5
#>  age=1:prop_permanent_logratio[p1/p3]  0.02394 1.24e-04 0.0760 55.8
#>  age=1:prop_permanent_logratio[p2/p3]  0.00616 2.26e-08 0.0562 42.0
#>  age=2:prop_permanent_logratio[p1/p2]  0.03187 4.03e-04 0.1221 31.1
#>  age=2:prop_permanent_logratio[p1/p3]  0.03199 7.89e-05 0.0984 47.5
#>  age=2:prop_permanent_logratio[p2/p3]  0.00796 3.35e-08 0.0708 40.8
#>  age=3:prop_permanent_logratio[p1/p2]  0.02124 2.80e-05 0.0771 24.6
#>  age=3:prop_permanent_logratio[p1/p3]  0.02426 5.21e-05 0.0729 51.5
#>  age=3:prop_permanent_logratio[p2/p3]  0.00591 2.50e-08 0.0516 52.8
#> 
#> Heritability of proportions
#>          parameter estimate  lower upper   ess
#>  age=1:h2_prop[p1]    0.266 0.0861 0.441  49.4
#>  age=1:h2_prop[p2]    0.356 0.1487 0.544  30.7
#>  age=1:h2_prop[p3]    0.297 0.1696 0.431  83.2
#>  age=2:h2_prop[p1]    0.131 0.0460 0.236  82.8
#>  age=2:h2_prop[p2]    0.211 0.1111 0.329  92.3
#>  age=2:h2_prop[p3]    0.093 0.0360 0.178  47.5
#>  age=3:h2_prop[p1]    0.383 0.2572 0.550 158.4
#>  age=3:h2_prop[p2]    0.425 0.2892 0.583 153.8
#>  age=3:h2_prop[p3]    0.258 0.1279 0.405  33.9
#> 
#> Repeatability
#>                  parameter estimate  lower upper   ess
#>  age=1:rep_logratio[p1/p2]    0.394 0.1534 0.553  22.5
#>  age=1:rep_logratio[p1/p3]    0.322 0.1972 0.494  31.0
#>  age=1:rep_logratio[p2/p3]    0.395 0.2335 0.549  64.5
#>         age=1:rep_prop[p1]    0.309 0.1037 0.495  41.4
#>         age=1:rep_prop[p2]    0.384 0.1544 0.539  31.8
#>         age=1:rep_prop[p3]    0.310 0.1854 0.442 101.1
#>  age=2:rep_logratio[p1/p2]    0.252 0.1638 0.365  70.2
#>  age=2:rep_logratio[p1/p3]    0.121 0.0478 0.221  47.2
#>  age=2:rep_logratio[p2/p3]    0.182 0.1019 0.274 135.7
#>         age=2:rep_prop[p1]    0.182 0.0957 0.297 130.1
#>         age=2:rep_prop[p2]    0.235 0.1325 0.350  98.5
#>         age=2:rep_prop[p3]    0.116 0.0561 0.201  62.5
#>  age=3:rep_logratio[p1/p2]    0.505 0.3858 0.623 108.2
#>  age=3:rep_logratio[p1/p3]    0.330 0.1826 0.480  30.9
#>  age=3:rep_logratio[p2/p3]    0.381 0.2620 0.517  99.9
#>         age=3:rep_prop[p1]    0.414 0.2665 0.579 116.8
#>         age=3:rep_prop[p2]    0.452 0.3275 0.594 224.9
#>         age=3:rep_prop[p3]    0.275 0.1449 0.426  35.0
#> 
#> Genetic correlations of proportions (shaped by the unit sum)
#>             parameter estimate  lower   upper   ess
#>  age=1:rG_prop[p1/p2]  -0.6056 -0.842 -0.1466  23.2
#>  age=1:rG_prop[p1/p3]  -0.3386 -0.738  0.0611  33.5
#>  age=1:rG_prop[p2/p3]  -0.5989 -0.886 -0.2522  49.5
#>  age=2:rG_prop[p1/p2]  -0.8113 -0.958 -0.5800  29.7
#>  age=2:rG_prop[p1/p3]  -0.0317 -0.586  0.4619  25.2
#>  age=2:rG_prop[p2/p3]  -0.5765 -0.891 -0.2400 128.6
#>  age=3:rG_prop[p1/p2]  -0.7825 -0.916 -0.5838  29.6
#>  age=3:rG_prop[p1/p3]  -0.3349 -0.591  0.0794  66.2
#>  age=3:rG_prop[p2/p3]  -0.3524 -0.662 -0.0553 114.4
#> 
#> Genetic correlations between groups or ages
#>              parameter estimate   lower   upper   ess
#>  rG_age=1_age=2[p1/p2]    0.461  0.1160  0.7248  42.2
#>  rG_age=1_age=2[p1/p3]    0.472  0.0795  0.7383  44.6
#>  rG_age=1_age=2[p2/p3]    0.592  0.3152  0.8119  44.1
#>  rG_age=1_age=3[p1/p2]   -0.290 -0.5984  0.0418  82.6
#>  rG_age=1_age=3[p1/p3]   -0.582 -0.8928 -0.2089  45.4
#>  rG_age=1_age=3[p2/p3]   -0.346 -0.6503  0.0322 126.3
#>  rG_age=2_age=3[p1/p2]    0.738  0.5076  0.9115  22.7
#>  rG_age=2_age=3[p1/p3]    0.478  0.0785  0.7800  29.5
#>  rG_age=2_age=3[p2/p3]    0.571  0.3087  0.8316  56.7
#> 
#> Monte Carlo seed: 847447734
#> Some effective sample sizes are below 400.
# }
```
