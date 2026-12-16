# Convergence diagnostics for a fitted model

Effective sample sizes, lag-1 autocorrelations and Heidelberger-Welch
tests of the fixed effects and variance components, with a verdict
first. Fixed effects of scaled covariates and Gaussian outside traits
are also given in original units. Parameters fixed by the model are left
out.

## Usage

``` r
comp_diagnostics(fit, file = NULL, ess_min = 400, autocorr_max = 0.1)
```

## Arguments

- fit:

  A `comp_animal` fit, or any MCMCglmm model.

- file:

  Optional path prefix, such as `"out/model1"`. Writes the printed
  report to `<file>_diagnostics.txt` and trace and density plots of
  `Sol` and `VCV` to `<file>_traces.pdf`.

- ess_min:

  Effective sample sizes below this are flagged.

- autocorr_max:

  Lag-1 autocorrelations above this are flagged.

## Value

An object of class `comp_diagnostics`: a list with the `verdict` (a data
frame), `ess` and `autocorr` (each a list with `Sol` and `VCV`),
`heidel`, and `fixed_original` (the fixed effects in original units, or
`NULL`). Printing it shows the report.

## See also

[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md).

Other convergence and prior checks:
[`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md),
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
comp_diagnostics(fit)
#> MCMC diagnostics (1000 kept draws)
#> 
#>  check                             value 
#>  Smallest effective sample size    44.300
#>  Largest lag-1 autocorrelation      0.875
#>  Heidelberger-Welch failures (VCV) 13.000
#>  worst                                                                                                                                                                                                                                                                                                           
#>  traitz3:traitz2.animal                                                                                                                                                                                                                                                                                          
#>  traitz1:traitz2.animal                                                                                                                                                                                                                                                                                          
#>  traitz2:traitz1.animal, traitz3:traitz1.animal, traitz1:traitz2.animal, traitz3:traitz2.animal, traitz1:traitz3.animal, traitz2:traitz3.animal, traitz3:traitz3.animal, traitz2:traitz1.units, traitz3:traitz1.units, traitz1:traitz2.units, traitz3:traitz2.units, traitz1:traitz3.units, traitz2:traitz3.units
#>  threshold status
#>  >= 400    CHECK 
#>  <= 0.1    CHECK 
#>  0         CHECK 
#> 
#> Some checks failed.
#> 
#> --- Effective sample sizes: fixed effects (Sol) ---
#> traitz1 traitz2 traitz3 
#>   909.8  1000.0   292.0 
#> 
#> --- Effective sample sizes: variance components (VCV) ---
#> traitz1:traitz1.animal traitz2:traitz1.animal traitz3:traitz1.animal 
#>                  127.7                   60.3                   45.5 
#> traitz1:traitz2.animal traitz2:traitz2.animal traitz3:traitz2.animal 
#>                   60.3                  132.1                   44.3 
#> traitz1:traitz3.animal traitz2:traitz3.animal traitz3:traitz3.animal 
#>                   45.5                   44.3                  121.7 
#>  traitz1:traitz1.units  traitz2:traitz1.units  traitz3:traitz1.units 
#>                   94.3                   89.4                   82.0 
#>  traitz1:traitz2.units  traitz2:traitz2.units  traitz3:traitz2.units 
#>                   89.4                  136.0                   82.9 
#>  traitz1:traitz3.units  traitz2:traitz3.units  traitz3:traitz3.units 
#>                   82.0                   82.9                  129.4 
#> 
#> --- Autocorrelation: fixed effects (Sol) ---
#>       traitz1 traitz2 traitz3
#> Lag 0   1.000   1.000   1.000
#> Lag 1   0.047   0.008   0.103
#> 
#> --- Autocorrelation: variance components (VCV) ---
#>       traitz1:traitz1.animal traitz2:traitz1.animal traitz3:traitz1.animal
#> Lag 0                  1.000                  1.000                  1.000
#> Lag 1                  0.636                  0.875                  0.857
#>       traitz1:traitz2.animal traitz2:traitz2.animal traitz3:traitz2.animal
#> Lag 0                  1.000                  1.000                  1.000
#> Lag 1                  0.875                  0.711                  0.857
#>       traitz1:traitz3.animal traitz2:traitz3.animal traitz3:traitz3.animal
#> Lag 0                  1.000                  1.000                  1.000
#> Lag 1                  0.857                  0.857                  0.721
#>       traitz1:traitz1.units traitz2:traitz1.units traitz3:traitz1.units
#> Lag 0                 1.000                 1.000                 1.000
#> Lag 1                 0.638                 0.604                 0.537
#>       traitz1:traitz2.units traitz2:traitz2.units traitz3:traitz2.units
#> Lag 0                 1.000                 1.000                 1.000
#> Lag 1                 0.604                 0.681                 0.598
#>       traitz1:traitz3.units traitz2:traitz3.units traitz3:traitz3.units
#> Lag 0                 1.000                 1.000                 1.000
#> Lag 1                 0.537                 0.598                 0.591
#> 
#> --- Heidelberger-Welch tests: variance components (VCV) ---
#>                                                      
#>                        Stationarity start     p-value
#>                        test         iteration        
#> traitz1:traitz1.animal passed        1        0.38316
#> traitz2:traitz1.animal passed        1        0.47449
#> traitz3:traitz1.animal passed        1        0.99334
#> traitz1:traitz2.animal passed        1        0.47449
#> traitz2:traitz2.animal passed        1        0.73759
#> traitz3:traitz2.animal failed       NA        0.03369
#> traitz1:traitz3.animal passed        1        0.99334
#> traitz2:traitz3.animal failed       NA        0.03369
#> traitz3:traitz3.animal passed        1        0.61261
#> traitz1:traitz1.units  passed        1        0.54212
#> traitz2:traitz1.units  passed        1        0.49018
#> traitz3:traitz1.units  passed        1        0.87528
#> traitz1:traitz2.units  passed        1        0.49018
#> traitz2:traitz2.units  passed        1        0.50632
#> traitz3:traitz2.units  failed       NA        0.00728
#> traitz1:traitz3.units  passed        1        0.87528
#> traitz2:traitz3.units  failed       NA        0.00728
#> traitz3:traitz3.units  passed        1        0.33761
#>                                                     
#>                        Halfwidth Mean      Halfwidth
#>                        test                         
#> traitz1:traitz1.animal passed     0.169297 0.00907  
#> traitz2:traitz1.animal failed    -0.002735 0.01007  
#> traitz3:traitz1.animal failed     0.011409 0.01021  
#> traitz1:traitz2.animal failed    -0.002735 0.01007  
#> traitz2:traitz2.animal passed     0.178599 0.01223  
#> traitz3:traitz2.animal <NA>             NA      NA  
#> traitz1:traitz3.animal failed     0.011409 0.01021  
#> traitz2:traitz3.animal <NA>             NA      NA  
#> traitz3:traitz3.animal failed     0.130093 0.01462  
#> traitz1:traitz1.units  passed     0.236720 0.00780  
#> traitz2:traitz1.units  failed     0.051674 0.00643  
#> traitz3:traitz1.units  failed     0.000255 0.00770  
#> traitz1:traitz2.units  failed     0.051674 0.00643  
#> traitz2:traitz2.units  passed     0.319747 0.00936  
#> traitz3:traitz2.units  <NA>             NA      NA  
#> traitz1:traitz3.units  failed     0.000255 0.00770  
#> traitz2:traitz3.units  <NA>             NA      NA  
#> traitz3:traitz3.units  passed     0.565125 0.01334  
# }
```
