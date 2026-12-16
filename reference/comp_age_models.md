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
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 150, n_sires = 15)
dat <- simulate_comp(ped, comp_params(), n_records = 3, ages = 1:3,
                     VA_slope = diag(0.1, 3))
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, repeated = TRUE, age = "age",
                       nitt = 3000, burnin = 1000, thin = 2)
cmp <- comp_age_models(fit, orders = 0:1, permanent_orders = 0:1)
cmp
#> Random regression models ranked by DIC (mean curve of degree 1)
#> 
#>  genetic permanent residual n_par     DIC   pD  dDIC
#>        1         1      one    48 11727.5 34.1   0.0
#>        1         0      one    33 11728.4 35.2   0.9
#>        0         1      one    33 12029.6 28.9 302.1
#>        0         0      one    18 12285.0 17.7 557.5
#> 
#> Seed: 1424414488
compQG(cmp$best, n_mc = 200)
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Range of h2 over all log-contrasts
#>     parameter estimate lower upper   ess
#>  age=1:h2_min    0.271 0.179 0.356  73.3
#>  age=1:h2_max    0.602 0.537 0.672 180.9
#>  age=2:h2_min    0.131 0.075 0.192  64.2
#>  age=2:h2_max    0.410 0.343 0.474 207.3
#>  age=3:h2_min    0.274 0.191 0.360 108.2
#>  age=3:h2_max    0.591 0.517 0.658 134.8
#> 
#> Leading genetic axis: share of genetic variance, clr loadings
#>         parameter estimate   lower    upper   ess
#>  age=1:gmax_share    0.436  0.3766  0.50746 228.7
#>    age=1:gmax[p1]    0.110 -0.6618  0.86363 367.2
#>    age=1:gmax[p2]   -0.316 -0.7834  0.42533 324.4
#>    age=1:gmax[p3]    0.679 -0.0140  0.86555 509.2
#>    age=1:gmax[p4]   -0.449 -0.8124 -0.00396 369.8
#>  age=2:gmax_share    0.436  0.3765  0.50713  64.7
#>    age=2:gmax[p1]    0.353 -0.3779  0.86161 288.5
#>    age=2:gmax[p2]   -0.656 -0.8655 -0.04737 276.1
#>    age=2:gmax[p3]    0.495 -0.4244  0.86472 302.4
#>    age=2:gmax[p4]   -0.117 -0.5839  0.34724 309.4
#>  age=3:gmax_share    0.432  0.3654  0.49899 157.1
#>    age=3:gmax[p1]    0.317 -0.3954  0.80828 256.4
#>    age=3:gmax[p2]   -0.504 -0.8581  0.24109 260.9
#>    age=3:gmax[p3]    0.586 -0.0735  0.86405 331.7
#>    age=3:gmax[p4]   -0.399 -0.8088  0.29724 323.8
#> 
#> Heritability of log-ratios
#>                 parameter estimate lower upper   ess
#>  age=1:h2_logratio[p1/p2]    0.585 0.510 0.651 121.8
#>  age=1:h2_logratio[p1/p3]    0.471 0.376 0.550 195.9
#>  age=1:h2_logratio[p1/p4]    0.380 0.292 0.477 110.1
#>  age=1:h2_logratio[p2/p3]    0.440 0.349 0.511 199.5
#>  age=1:h2_logratio[p2/p4]    0.310 0.230 0.409 138.6
#>  age=1:h2_logratio[p3/p4]    0.380 0.292 0.458 289.6
#>  age=2:h2_logratio[p1/p2]    0.398 0.336 0.469 231.5
#>  age=2:h2_logratio[p1/p3]    0.274 0.199 0.355  94.8
#>  age=2:h2_logratio[p1/p4]    0.198 0.128 0.264  56.7
#>  age=2:h2_logratio[p2/p3]    0.273 0.202 0.346 120.7
#>  age=2:h2_logratio[p2/p4]    0.172 0.124 0.235  96.9
#>  age=2:h2_logratio[p3/p4]    0.183 0.122 0.240 297.6
#>  age=3:h2_logratio[p1/p2]    0.581 0.498 0.645 139.5
#>  age=3:h2_logratio[p1/p3]    0.427 0.326 0.512 115.9
#>  age=3:h2_logratio[p1/p4]    0.361 0.253 0.446  93.2
#>  age=3:h2_logratio[p2/p3]    0.438 0.354 0.513 240.4
#>  age=3:h2_logratio[p2/p4]    0.330 0.248 0.408 181.1
#>  age=3:h2_logratio[p3/p4]    0.364 0.286 0.450 188.1
#> 
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>                 parameter estimate  lower  upper   ess
#>  age=1:VA_logratio[p1/p2]    0.606  0.479  0.742 376.2
#>  age=1:VA_logratio[p1/p3]    0.587  0.423  0.756 230.7
#>  age=1:VA_logratio[p1/p4]    0.521  0.366  0.703 135.1
#>  age=1:VA_logratio[p2/p3]    0.582  0.425  0.737 258.4
#>  age=1:VA_logratio[p2/p4]    0.445  0.282  0.623 138.1
#>  age=1:VA_logratio[p3/p4]    0.646  0.478  0.872 285.2
#>        age=1:CVA_prop[p1]   31.590 27.849 35.452 324.7
#>        age=1:CVA_prop[p2]   39.432 35.130 44.014 355.5
#>        age=1:CVA_prop[p3]   45.274 39.133 51.678 239.0
#>        age=1:CVA_prop[p4]   49.433 41.430 58.252  86.5
#>  age=2:VA_logratio[p1/p2]    0.272  0.214  0.336 283.4
#>  age=2:VA_logratio[p1/p3]    0.240  0.161  0.317 122.3
#>  age=2:VA_logratio[p1/p4]    0.203  0.127  0.284  58.8
#>  age=2:VA_logratio[p2/p3]    0.274  0.191  0.362 141.7
#>  age=2:VA_logratio[p2/p4]    0.203  0.139  0.283  99.3
#>  age=2:VA_logratio[p3/p4]    0.232  0.147  0.315 306.0
#>        age=2:CVA_prop[p1]   21.473 18.526 24.410 136.5
#>        age=2:CVA_prop[p2]   28.637 25.348 32.103 307.3
#>        age=2:CVA_prop[p3]   30.235 25.057 35.143  88.3
#>        age=2:CVA_prop[p4]   30.970 25.595 37.917  71.0
#>  age=3:VA_logratio[p1/p2]    0.590  0.461  0.717 363.4
#>  age=3:VA_logratio[p1/p3]    0.485  0.332  0.641 136.0
#>  age=3:VA_logratio[p1/p4]    0.486  0.304  0.649 107.2
#>  age=3:VA_logratio[p2/p3]    0.579  0.426  0.737 245.5
#>  age=3:VA_logratio[p2/p4]    0.489  0.330  0.654 191.9
#>  age=3:VA_logratio[p3/p4]    0.601  0.407  0.786 255.8
#>        age=3:CVA_prop[p1]   30.184 26.188 34.122 183.6
#>        age=3:CVA_prop[p2]   40.755 36.387 45.114 428.0
#>        age=3:CVA_prop[p3]   41.390 34.518 47.229 146.8
#>        age=3:CVA_prop[p4]   49.832 41.608 58.481 137.0
#> 
#> Variance shares of other random effects
#>                             parameter estimate    lower  upper   ess
#>  age=1:prop_permanent_logratio[p1/p2]   0.0305 1.20e-03 0.0802  56.5
#>  age=1:prop_permanent_logratio[p1/p3]   0.0285 2.82e-03 0.0788  54.8
#>  age=1:prop_permanent_logratio[p1/p4]   0.0256 2.73e-03 0.0720  52.9
#>  age=1:prop_permanent_logratio[p2/p3]   0.0317 2.44e-03 0.0792  29.5
#>  age=1:prop_permanent_logratio[p2/p4]   0.0265 2.64e-03 0.0607 100.6
#>  age=1:prop_permanent_logratio[p3/p4]   0.0243 4.60e-07 0.0789  80.9
#>  age=2:prop_permanent_logratio[p1/p2]   0.0239 5.48e-05 0.0584  77.3
#>  age=2:prop_permanent_logratio[p1/p3]   0.0181 2.08e-04 0.0666  26.6
#>  age=2:prop_permanent_logratio[p1/p4]   0.0167 3.68e-04 0.0587  31.1
#>  age=2:prop_permanent_logratio[p2/p3]   0.0288 8.21e-05 0.0763  37.2
#>  age=2:prop_permanent_logratio[p2/p4]   0.0244 1.51e-04 0.0628  52.6
#>  age=2:prop_permanent_logratio[p3/p4]   0.0178 1.02e-08 0.0621  78.8
#>  age=3:prop_permanent_logratio[p1/p2]   0.0279 9.87e-04 0.0820  35.3
#>  age=3:prop_permanent_logratio[p1/p3]   0.0253 2.46e-03 0.0754  47.8
#>  age=3:prop_permanent_logratio[p1/p4]   0.0323 3.08e-03 0.0902  50.3
#>  age=3:prop_permanent_logratio[p2/p3]   0.0292 1.37e-03 0.0664  70.2
#>  age=3:prop_permanent_logratio[p2/p4]   0.0304 2.39e-03 0.0769  56.1
#>  age=3:prop_permanent_logratio[p3/p4]   0.0254 5.13e-07 0.0837  93.0
#> 
#> Heritability of proportions
#>          parameter estimate  lower upper ess
#>  age=1:h2_prop[p1]    0.541 0.4106 0.679 472
#>  age=1:h2_prop[p2]    0.493 0.3876 0.636 529
#>  age=1:h2_prop[p3]    0.375 0.2704 0.496 352
#>  age=1:h2_prop[p4]    0.225 0.1435 0.342 182
#>  age=2:h2_prop[p1]    0.356 0.2545 0.459 221
#>  age=2:h2_prop[p2]    0.339 0.2515 0.440 511
#>  age=2:h2_prop[p3]    0.223 0.1394 0.305 172
#>  age=2:h2_prop[p4]    0.112 0.0562 0.165  96
#>  age=3:h2_prop[p1]    0.507 0.3827 0.646 225
#>  age=3:h2_prop[p2]    0.498 0.3757 0.623 750
#>  age=3:h2_prop[p3]    0.356 0.2369 0.471 283
#>  age=3:h2_prop[p4]    0.229 0.1360 0.323 284
#> 
#> Repeatability
#>                  parameter estimate  lower upper ess
#>  age=1:rep_logratio[p1/p2]    0.620 0.5646 0.678 418
#>  age=1:rep_logratio[p1/p3]    0.504 0.4272 0.576 235
#>  age=1:rep_logratio[p1/p4]    0.410 0.3303 0.486 156
#>  age=1:rep_logratio[p2/p3]    0.475 0.4097 0.552 293
#>  age=1:rep_logratio[p2/p4]    0.339 0.2594 0.436 138
#>  age=1:rep_logratio[p3/p4]    0.409 0.3352 0.502 284
#>         age=1:rep_prop[p1]    0.570 0.4401 0.707 674
#>         age=1:rep_prop[p2]    0.525 0.4097 0.660 752
#>         age=1:rep_prop[p3]    0.407 0.3024 0.525 427
#>         age=1:rep_prop[p4]    0.245 0.1538 0.345 182
#>  age=2:rep_logratio[p1/p2]    0.424 0.3612 0.478 380
#>  age=2:rep_logratio[p1/p3]    0.297 0.2367 0.364 223
#>  age=2:rep_logratio[p1/p4]    0.218 0.1623 0.274 148
#>  age=2:rep_logratio[p2/p3]    0.305 0.2471 0.369 327
#>  age=2:rep_logratio[p2/p4]    0.200 0.1462 0.252 183
#>  age=2:rep_logratio[p3/p4]    0.204 0.1487 0.264 363
#>         age=2:rep_prop[p1]    0.374 0.2867 0.478 497
#>         age=2:rep_prop[p2]    0.367 0.2799 0.474 850
#>         age=2:rep_prop[p3]    0.248 0.1773 0.331 452
#>         age=2:rep_prop[p4]    0.128 0.0733 0.187 193
#>  age=3:rep_logratio[p1/p2]    0.612 0.5510 0.668 370
#>  age=3:rep_logratio[p1/p3]    0.457 0.3692 0.535 179
#>  age=3:rep_logratio[p1/p4]    0.402 0.3123 0.484 118
#>  age=3:rep_logratio[p2/p3]    0.470 0.3949 0.535 293
#>  age=3:rep_logratio[p2/p4]    0.364 0.2907 0.447 179
#>  age=3:rep_logratio[p3/p4]    0.396 0.3188 0.475 168
#>         age=3:rep_prop[p1]    0.543 0.4083 0.664 766
#>         age=3:rep_prop[p2]    0.529 0.4199 0.666 874
#>         age=3:rep_prop[p3]    0.379 0.2766 0.491 420
#>         age=3:rep_prop[p4]    0.248 0.1697 0.362 235
#> 
#> Genetic correlations of proportions (shaped by the unit sum)
#>             parameter estimate  lower   upper   ess
#>  age=1:rG_prop[p1/p2]  -0.7609 -0.836 -0.6538 217.7
#>  age=1:rG_prop[p1/p3]  -0.4377 -0.584 -0.2953 284.8
#>  age=1:rG_prop[p1/p4]  -0.2313 -0.427 -0.0131 156.9
#>  age=1:rG_prop[p2/p3]  -0.2034 -0.367 -0.0116 263.3
#>  age=1:rG_prop[p2/p4]   0.0994 -0.115  0.3112 176.2
#>  age=1:rG_prop[p3/p4]  -0.1557 -0.387  0.0874  72.6
#>  age=2:rG_prop[p1/p2]  -0.7445 -0.856 -0.6404 132.5
#>  age=2:rG_prop[p1/p3]  -0.4198 -0.581 -0.2538 147.3
#>  age=2:rG_prop[p1/p4]  -0.2392 -0.421  0.0365  93.3
#>  age=2:rG_prop[p2/p3]  -0.2598 -0.442 -0.0560 233.7
#>  age=2:rG_prop[p2/p4]   0.0394 -0.171  0.2606 130.3
#>  age=2:rG_prop[p3/p4]  -0.0277 -0.376  0.2597  51.4
#>  age=3:rG_prop[p1/p2]  -0.7343 -0.828 -0.6222 202.8
#>  age=3:rG_prop[p1/p3]  -0.4027 -0.555 -0.2074 195.5
#>  age=3:rG_prop[p1/p4]  -0.1862 -0.399  0.0244 125.1
#>  age=3:rG_prop[p2/p3]  -0.2800 -0.445 -0.0961 233.2
#>  age=3:rG_prop[p2/p4]   0.0450 -0.142  0.2360 245.6
#>  age=3:rG_prop[p3/p4]  -0.1706 -0.440  0.0882  62.7
#> 
#> Genetic correlations between groups or ages
#>              parameter estimate  lower   upper   ess
#>  rG_age=1_age=2[p1/p2]   0.6817  0.599  0.7550 375.4
#>  rG_age=1_age=2[p1/p3]   0.7100  0.609  0.8021 188.1
#>  rG_age=1_age=2[p1/p4]   0.6527  0.503  0.7748  71.5
#>  rG_age=1_age=2[p2/p3]   0.6892  0.595  0.7864 227.2
#>  rG_age=1_age=2[p2/p4]   0.6473  0.499  0.7607  87.9
#>  rG_age=1_age=2[p3/p4]   0.6307  0.490  0.7494 215.0
#>  rG_age=1_age=3[p1/p2]  -0.0903 -0.236  0.0837 221.2
#>  rG_age=1_age=3[p1/p3]  -0.1031 -0.312  0.1211 164.8
#>  rG_age=1_age=3[p1/p4]  -0.1940 -0.411  0.0902  67.8
#>  rG_age=1_age=3[p2/p3]  -0.0594 -0.252  0.1427 174.0
#>  rG_age=1_age=3[p2/p4]  -0.1296 -0.407  0.1258 104.1
#>  rG_age=1_age=3[p3/p4]  -0.2724 -0.486 -0.0398 283.0
#>  rG_age=2_age=3[p1/p2]   0.6677  0.577  0.7546 228.8
#>  rG_age=2_age=3[p1/p3]   0.6311  0.494  0.7500 160.3
#>  rG_age=2_age=3[p1/p4]   0.6206  0.474  0.7505 114.3
#>  rG_age=2_age=3[p2/p3]   0.6849  0.584  0.7896 249.6
#>  rG_age=2_age=3[p2/p4]   0.6799  0.531  0.8326 108.0
#>  rG_age=2_age=3[p3/p4]   0.5884  0.439  0.7209 219.4
#> 
#> Monte Carlo seed: 1424414488
#> Some effective sample sizes are below 400.
# }
```
