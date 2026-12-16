# Outside traits

Fitting a composition jointly with another trait, such as body mass
index or udder health, estimates the genetic covariance between them.
The genetic and residual matrices then cover the ilr coordinates and the
outside traits together.

Outside traits can be continuous (`"gaussian"`), counts (`"poisson"`) or
binary (`"threshold"`).

``` r

library(compQG)
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
tp <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                  h2 = 0.3)
dat <- simulate_comp(ped, tp)
parts <- c("neut", "lymph", "mono", "eos")
```

## 1. A continuous trait

[`simulate_trait()`](https://alexisgarretson.com/compQG/reference/simulate_trait.md)
adds a trait whose genetic value is part composition, part its own. Here
body mass index has heritability 0.4, and half of its genetic variance
comes from the genetic value of log(neut / lymph). The true value of
every summary is attached:

``` r

dat <- simulate_trait(dat, ped, name = "bmi", h2 = 0.4, R2_genetic = 0.5,
                      logratio = "neut/lymph", mean = 25, var = 4)
truth <- attr(dat, "trait_truth")
round(truth[grepl("h2_trait|R2_genetic|rG_logratio_trait\\[bmi ~ neut/",
                  names(truth))], 2)
#>                       h2_trait[bmi]                     R2_genetic[bmi] rG_logratio_trait[bmi ~ neut/lymph]  rG_logratio_trait[bmi ~ neut/mono] 
#>                                0.40                                0.50                                0.71                                0.31 
#>   rG_logratio_trait[bmi ~ neut/eos] 
#>                                0.33
```

Name the trait in `traits`:

``` r
fit <- fit_comp_animal(dat, parts, ped, traits = "bmi",
                       nitt = 23000, burnin = 3000, thin = 20)
#> 
Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000
#> iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA ?

Sampling ■ 0/23000 iterations | ETA
#> ?

Sampling ■■ 1000/23000 iterations | ETA 2m

Sampling ■■ 1000/23000 iterations | ETA 2m

Sampling ■■ 1000/23000 iterations | ETA 2m

Sampling ■■ 1000/23000 iterations | ETA
#> 3m

Sampling ■■ 1000/23000 iterations | ETA 3m

Sampling ■■ 1000/23000 iterations | ETA 3m

Sampling ■■ 1000/23000 iterations | ETA 3m

Sampling ■■ 1000/23000 iterations | ETA
#> 3m

Sampling ■■ 1000/23000 iterations | ETA 4m

Sampling ■■ 1000/23000 iterations | ETA 4m

Sampling ■■■■ 2000/23000 iterations | ETA 2m

Sampling ■■■■ 2000/23000 iterations |
#> ETA 2m

Sampling ■■■■ 2000/23000 iterations | ETA 2m

Sampling ■■■■ 2000/23000 iterations | ETA 2m

Sampling ■■■■ 2000/23000 iterations | ETA 2m

Sampling ■■■■ 2000/23000
#> iterations | ETA 2m

Sampling ■■■■ 2000/23000 iterations | ETA 2m

Sampling ■■■■ 2000/23000 iterations | ETA 2m

Sampling ■■■■ 2000/23000 iterations | ETA 3m

Sampling ■■■■
#> 2000/23000 iterations | ETA 3m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA
#> 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000
#> iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling ■■■■■ 3000/23000 iterations | ETA 2m

Sampling
#> ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations |
#> ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■
#> 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■ 4000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA
#> 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■
#> 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations |
#> ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■ 5000/23000 iterations | ETA 2m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■ 6000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■ 6000/23000
#> iterations | ETA 2m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 2m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 2m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 2m

Sampling ■■■■■■■■■ 6000/23000 iterations | ETA 2m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■
#> 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■ 7000/23000 iterations | ETA 2m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■
#> 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■ 8000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■ 9000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■ 10000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■ 11000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■
#> 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations
#> | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■ 12000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000
#> iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■
#> 13000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■ 13000/23000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 45s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 45s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000
#> iterations | ETA 45s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 46s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 46s

Sampling
#> ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 46s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 47s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations |
#> ETA 47s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 47s

Sampling ■■■■■■■■■■■■■■■■■■■ 14000/23000 iterations | ETA 48s

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 15000/23000 iterations | ETA 40s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 40s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 40s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 41s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 41s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000
#> iterations | ETA 41s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 41s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 42s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 42s

Sampling ■■■■■■■■■■■■■■■■■■■■■ 15000/23000 iterations | ETA 42s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000
#> iterations | ETA 35s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 35s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 35s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 35s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 36s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000
#> iterations | ETA 36s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 36s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 36s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 37s

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 16000/23000 iterations | ETA 37s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000
#> iterations | ETA 30s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 30s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 30s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 30s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 31s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000
#> iterations | ETA 31s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 31s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 31s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 31s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 17000/23000 iterations | ETA 31s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000
#> iterations | ETA 25s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 25s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 25s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 25s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 25s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000
#> iterations | ETA 26s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 26s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 26s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 26s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 18000/23000 iterations | ETA 26s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 19000/23000 iterations | ETA 20s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA 20s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA
#> 20s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA 20s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA 20s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA 20s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA 21s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 19000/23000 iterations | ETA 21s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA 21s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 19000/23000 iterations | ETA
#> 21s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 15s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 20000/23000 iterations | ETA 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA
#> 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 15s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 16s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 20000/23000 iterations | ETA 16s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA
#> 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 21000/23000 iterations | ETA 10s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations |
#> ETA 5s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22000/23000 iterations | ETA 5s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 22999/23000 iterations | ETA 0s


s <- compQG(fit, seed = 1)
s[grepl("trait|R2_genetic", s$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Heritability of outside traits
#>      parameter estimate lower upper ess
#>  h2_trait[bmi]    0.504 0.403 0.605 639
#> 
#> Share of trait genetic variance explained by the composition
#>        parameter estimate lower upper ess
#>  R2_genetic[bmi]    0.542 0.373 0.717 274
#> 
#> Genetic correlations of traits with proportions
#>                   parameter estimate  lower  upper ess
#>   rG_prop_trait[bmi ~ neut]  0.63192  0.489  0.768 284
#>  rG_prop_trait[bmi ~ lymph] -0.70639 -0.815 -0.559 302
#>   rG_prop_trait[bmi ~ mono] -0.00488 -0.224  0.211 356
#>    rG_prop_trait[bmi ~ eos]  0.14347 -0.118  0.371 300
#> 
#> Genetic correlations of traits with log-ratios
#>                            parameter estimate   lower  upper ess
#>  rG_logratio_trait[bmi ~ neut/lymph]    0.711  0.5809  0.824 302
#>   rG_logratio_trait[bmi ~ neut/mono]    0.307  0.0869  0.484 356
#>    rG_logratio_trait[bmi ~ neut/eos]    0.210 -0.0362  0.441 311
#>  rG_logratio_trait[bmi ~ lymph/mono]   -0.468 -0.6329 -0.261 340
#>   rG_logratio_trait[bmi ~ lymph/eos]   -0.566 -0.7426 -0.370 276
#>    rG_logratio_trait[bmi ~ mono/eos]   -0.111 -0.3446  0.126 310
#> 
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

### The new rows

| Row | Meaning |
|----|----|
| `h2_trait[bmi]` | Heritability of the trait |
| `R2_genetic[bmi]` | Share of the trait’s genetic variance explained by the composition’s genetic values, all parts at once |
| `rG_prop_trait[bmi ~ part]` | Genetic correlation between the trait and that part’s proportion |
| `rG_logratio_trait[bmi ~ a/b]` | Genetic correlation between the trait and log(a / b) |
| `rG_traits[x ~ y]` | With several outside traits: their genetic correlation |

`R2_genetic` is the squared multiple genetic correlation between the
trait and the whole composition: the share of the trait’s genetic
variance that runs through the composition. It does not depend on the
basis or on a choice of parts.

`rG_logratio_trait` shows which log-ratios carry the shared genetics,
free of the unit sum. Here `rG_logratio_trait[bmi ~ neut/lymph]` stands
out, as it should. Add your own log-ratios or balances with
`logratios =`:

``` r

s_lr <- compQG(fit, seed = 1, logratios = c("neut+mono+eos/lymph"))
s_lr[grepl("^rG_logratio_trait\\[bmi ~ neut\\+", s_lr$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Genetic correlations of traits with log-ratios
#>                                     parameter estimate lower upper ess
#>  rG_logratio_trait[bmi ~ neut+mono+eos/lymph]    0.675 0.524 0.807 304
#> 
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

`rG_prop_trait` is shaped by closure: a trait’s genetic covariances with
all the parts sum to zero, so a positive correlation with one part
forces a negative one elsewhere.

``` r

plot(s, sections = c("trait_h2", "trait_r2", "trait_lr", "trait_prop"))
```

![plot of chunk trait-plot](figures/outside-traits-trait-plot-1.png)

### Scaling

Each Gaussian outside trait is centred and rescaled to the average
variance of the ilr coordinates before fitting, so one prior suits both.
The centres and scales are in `fit$trait_scaling`, and none of the
summaries depend on the rescaling.
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
reports the trait’s fixed effects back in its own units.

Missing values in outside traits are allowed: MCMCglmm imputes them from
the model, so individuals with a composition but no trait value still
inform the composition’s parameters. Covariates, `by` and `random` work
as before.

## 2. Counts and binary traits

Set `trait_family` for each trait. Their heritabilities and correlations
are on the latent scale: the log scale for `"poisson"`, the liability
scale for `"threshold"`.

``` r

dat <- simulate_trait(dat, ped, name = "infections", family = "poisson",
                      h2 = 0.3, R2_genetic = 0.4, logratio = "neut/lymph",
                      mean = 0.5, var = 0.5)
dat <- simulate_trait(dat, ped, name = "diabetic", family = "threshold",
                      h2 = 0.4, R2_genetic = 0.4, logratio = "mono/eos",
                      prevalence = 0.2)
table(dat$diabetic)
#> 
#>    0    1 
#> 1265  335
```

``` r
fit_ng <- fit_comp_animal(dat, parts, ped,
                          traits = c("infections", "diabetic"),
                          trait_family = c("poisson", "threshold"),
                          nitt = 43000, burnin = 3000, thin = 40)
#> 
Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000
#> iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA
#> ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000
#> iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA
#> ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000
#> iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■ 0/43000 iterations | ETA ?

Sampling ■■ 1000/43000 iterations | ETA 10m

Sampling ■■ 1000/43000 iterations
#> | ETA 10m

Sampling ■■ 1000/43000 iterations | ETA 10m

Sampling ■■ 1000/43000 iterations | ETA 11m

Sampling ■■ 1000/43000 iterations | ETA 11m

Sampling ■■ 1000/43000
#> iterations | ETA 12m

Sampling ■■ 1000/43000 iterations | ETA 12m

Sampling ■■ 1000/43000 iterations | ETA 12m

Sampling ■■ 1000/43000 iterations | ETA 13m

Sampling ■■
#> 1000/43000 iterations | ETA 13m

Sampling ■■ 1000/43000 iterations | ETA 13m

Sampling ■■ 1000/43000 iterations | ETA 14m

Sampling ■■ 1000/43000 iterations | ETA 14m

Sampling
#> ■■ 1000/43000 iterations | ETA 14m

Sampling ■■ 1000/43000 iterations | ETA 15m

Sampling ■■ 1000/43000 iterations | ETA 15m

Sampling ■■ 1000/43000 iterations | ETA
#> 15m

Sampling ■■ 1000/43000 iterations | ETA 16m

Sampling ■■ 1000/43000 iterations | ETA 16m

Sampling ■■ 1000/43000 iterations | ETA 17m

Sampling ■■ 1000/43000 iterations |
#> ETA 17m

Sampling ■■ 1000/43000 iterations | ETA 17m

Sampling ■■ 1000/43000 iterations | ETA 18m

Sampling ■■ 1000/43000 iterations | ETA 18m

Sampling ■■ 1000/43000
#> iterations | ETA 18m

Sampling ■■ 2000/43000 iterations | ETA 9m

Sampling ■■ 2000/43000 iterations | ETA 9m

Sampling ■■ 2000/43000 iterations | ETA 9m

Sampling ■■ 2000/43000
#> iterations | ETA 10m

Sampling ■■ 2000/43000 iterations | ETA 10m

Sampling ■■ 2000/43000 iterations | ETA 10m

Sampling ■■ 2000/43000 iterations | ETA 10m

Sampling ■■
#> 2000/43000 iterations | ETA 10m

Sampling ■■ 2000/43000 iterations | ETA 10m

Sampling ■■ 2000/43000 iterations | ETA 11m

Sampling ■■ 2000/43000 iterations | ETA 11m

Sampling
#> ■■ 2000/43000 iterations | ETA 11m

Sampling ■■ 2000/43000 iterations | ETA 11m

Sampling ■■ 2000/43000 iterations | ETA 11m

Sampling ■■ 2000/43000 iterations | ETA
#> 11m

Sampling ■■ 2000/43000 iterations | ETA 12m

Sampling ■■ 2000/43000 iterations | ETA 12m

Sampling ■■ 2000/43000 iterations | ETA 12m

Sampling ■■ 2000/43000 iterations |
#> ETA 12m

Sampling ■■ 2000/43000 iterations | ETA 12m

Sampling ■■ 2000/43000 iterations | ETA 13m

Sampling ■■ 2000/43000 iterations | ETA 13m

Sampling ■■ 2000/43000
#> iterations | ETA 13m

Sampling ■■ 2000/43000 iterations | ETA 13m

Sampling ■■ 2000/43000 iterations | ETA 13m

Sampling ■■ 2000/43000 iterations | ETA 13m

Sampling ■■■
#> 3000/43000 iterations | ETA 9m

Sampling ■■■ 3000/43000 iterations | ETA 9m

Sampling ■■■ 3000/43000 iterations | ETA 9m

Sampling ■■■ 3000/43000 iterations | ETA 9m

Sampling
#> ■■■ 3000/43000 iterations | ETA 9m

Sampling ■■■ 3000/43000 iterations | ETA 9m

Sampling ■■■ 3000/43000 iterations | ETA 9m

Sampling ■■■ 3000/43000 iterations | ETA
#> 10m

Sampling ■■■ 3000/43000 iterations | ETA 10m

Sampling ■■■ 3000/43000 iterations | ETA 10m

Sampling ■■■ 3000/43000 iterations | ETA 10m

Sampling ■■■ 3000/43000
#> iterations | ETA 10m

Sampling ■■■ 3000/43000 iterations | ETA 10m

Sampling ■■■ 3000/43000 iterations | ETA 10m

Sampling ■■■ 3000/43000 iterations | ETA 10m

Sampling ■■■
#> 3000/43000 iterations | ETA 10m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA
#> 11m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000
#> iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA 11m

Sampling ■■■ 3000/43000 iterations | ETA 12m

Sampling ■■■
#> 3000/43000 iterations | ETA 12m

Sampling ■■■ 3000/43000 iterations | ETA 12m

Sampling ■■■ 3000/43000 iterations | ETA 12m

Sampling ■■■■ 4000/43000 iterations | ETA
#> 9m

Sampling ■■■■ 4000/43000 iterations | ETA 9m

Sampling ■■■■ 4000/43000 iterations | ETA 9m

Sampling ■■■■ 4000/43000 iterations | ETA 9m

Sampling ■■■■ 4000/43000
#> iterations | ETA 9m

Sampling ■■■■ 4000/43000 iterations | ETA 9m

Sampling ■■■■ 4000/43000 iterations | ETA 9m

Sampling ■■■■ 4000/43000 iterations | ETA 9m

Sampling ■■■■
#> 4000/43000 iterations | ETA 9m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA
#> 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000
#> iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■
#> 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 10m

Sampling ■■■■ 4000/43000 iterations | ETA 11m

Sampling ■■■■ 4000/43000 iterations | ETA
#> 11m

Sampling ■■■■ 4000/43000 iterations | ETA 11m

Sampling ■■■■ 4000/43000 iterations | ETA 11m

Sampling ■■■■ 4000/43000 iterations | ETA 11m

Sampling ■■■■ 4000/43000
#> iterations | ETA 11m

Sampling ■■■■ 4000/43000 iterations | ETA 11m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■
#> 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA
#> 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000
#> iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■ 5000/43000 iterations | ETA 9m

Sampling ■■■■
#> 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA
#> 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000
#> iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■
#> 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA 10m

Sampling ■■■■ 5000/43000 iterations | ETA
#> 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000
#> iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■
#> 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA
#> 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000
#> iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 9m

Sampling ■■■■■
#> 6000/43000 iterations | ETA 9m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■ 6000/43000 iterations | ETA
#> 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■ 6000/43000
#> iterations | ETA 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■ 6000/43000 iterations | ETA 10m

Sampling ■■■■■■ 7000/43000 iterations | ETA 8m

Sampling
#> ■■■■■■ 7000/43000 iterations | ETA 8m

Sampling ■■■■■■ 7000/43000 iterations | ETA 8m

Sampling ■■■■■■ 7000/43000 iterations | ETA 8m

Sampling ■■■■■■ 7000/43000 iterations |
#> ETA 8m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■
#> 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA
#> 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000
#> iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling
#> ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations |
#> ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■
#> 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 9m

Sampling ■■■■■■ 7000/43000 iterations | ETA 10m

Sampling ■■■■■■■ 8000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■
#> 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 8m

Sampling ■■■■■■■
#> 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA
#> 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■
#> 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA
#> 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■
#> 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 8000/43000 iterations | ETA
#> 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■
#> 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■
#> 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■
#> 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 8m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA
#> 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■
#> 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA 9m

Sampling ■■■■■■■ 9000/43000 iterations | ETA
#> 9m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■
#> 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000
#> iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■
#> 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000
#> iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■
#> 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000
#> iterations | ETA 8m

Sampling ■■■■■■■■ 10000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling
#> ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■
#> 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000
#> iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling
#> ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■
#> 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000
#> iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■■■ 11000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling
#> ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■
#> 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling
#> ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■
#> 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000
#> iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA
#> 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■ 12000/43000 iterations | ETA 8m

Sampling
#> ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■
#> 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations |
#> ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling
#> ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■
#> 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations |
#> ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 8m

Sampling
#> ■■■■■■■■■■ 13000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■■ 13000/43000 iterations | ETA 8m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■
#> 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations |
#> ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling
#> ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■
#> 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations |
#> ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■ 14000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling
#> ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■
#> 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations |
#> ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling
#> ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■
#> 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000
#> iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■ 15000/43000 iterations |
#> ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA
#> 7m

Sampling ■■■■■■■■■■■■ 16000/43000 iterations | ETA 7m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■ 17000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 18000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■ 19000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA 6m

Sampling ■■■■■■■■■■■■■■■ 20000/43000 iterations | ETA
#> 6m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations |
#> ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations
#> | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■
#> 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations |
#> ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations
#> | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 21000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■
#> 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations |
#> ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations
#> | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■
#> 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations |
#> ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■ 22000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■
#> 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations
#> | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■
#> 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations
#> | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■ 23000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000
#> iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■
#> 24000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■
#> 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA
#> 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000
#> iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■
#> 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling ■■■■■■■■■■■■■■■■■■ 24000/43000 iterations | ETA 5m

Sampling
#> ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA
#> 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000
#> iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■
#> 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA
#> 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000
#> iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■
#> 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA
#> 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■ 25000/43000
#> iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■
#> 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA
#> 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000
#> iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■
#> 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA
#> 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000
#> iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■
#> 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■ 26000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations |
#> ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■
#> 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations |
#> ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■
#> 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations |
#> ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■
#> 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations |
#> ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■ 27000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations
#> | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations
#> | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations
#> | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 28000/43000 iterations | ETA 4m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations
#> | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations
#> | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations
#> | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations
#> | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■ 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■
#> 29000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■ 30000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 31000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000
#> iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■ 32000/43000 iterations | ETA 3m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000
#> iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000
#> iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000
#> iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000
#> iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000
#> iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000
#> iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■ 33000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 34000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■
#> 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■ 35000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA
#> 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■ 36000/43000 iterations | ETA 2m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■ 37000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 38000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■
#> 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA
#> 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 39000/43000 iterations | ETA 1m

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 42s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 40000/43000 iterations | ETA 43s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 28s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 41000/43000 iterations | ETA 29s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42000/43000 iterations | ETA 14s

Sampling
#> ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■ 42999/43000 iterations | ETA 0s
```

### On the observed scale

With the QGglmm package installed, `observed = TRUE` adds, for each
Poisson and binary threshold trait, its heritability on the scale it was
measured on (counts, or 0/1) and its expected count or prevalence (de
Villemereuil et al. 2016):

``` r

s_ng <- compQG(fit_ng, seed = 1, observed = TRUE, prop_method = "delta")
s_ng[grepl("_trait\\[(infections|diabetic)\\]|R2_genetic", s_ng$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Heritability of outside traits
#>             parameter estimate lower upper ess
#>  h2_trait[infections]    0.256 0.131 0.384 610
#>    h2_trait[diabetic]    0.351 0.211 0.509 602
#> 
#> Outside traits on the observed scale
#>                   parameter estimate  lower upper  ess
#>    h2_obs_trait[infections]    0.115 0.0557 0.174  636
#>  mean_obs_trait[infections]    2.155 1.9982 2.315 1000
#>      h2_obs_trait[diabetic]    0.172 0.1016 0.249  627
#>    mean_obs_trait[diabetic]    0.198 0.1676 0.224 1000
#> 
#> Share of trait genetic variance explained by the composition
#>               parameter estimate lower upper ess
#>  R2_genetic[infections]    0.535 0.259 0.781 177
#>    R2_genetic[diabetic]    0.416 0.164 0.653 264
#> 
#> Latent scale: infections (poisson), diabetic (threshold).
#> Some effective sample sizes are below 400.
```

- `h2_trait[x]`: latent-scale heritability;
- `h2_obs_trait[x]`: observed-scale heritability, usually lower;
- `mean_obs_trait[x]`: expected count, or prevalence.

Genetic correlations are not repeated: with these links, the
observed-scale genetic covariances of a trait are its latent ones times
one factor, so every `rG_*_trait` value holds on both scales. Ordered
threshold traits with more than two categories are skipped with a
message.

### Things to know about threshold traits

- The residual variance of a threshold trait cannot be estimated, so it
  is fixed at 1. MCMCglmm can only fix the last block of a residual
  matrix, so threshold traits are placed after all others in the model.
  Threshold traits have zero residual covariance with each other.
- `threshold_prior = "probit"` (the default) gives their means a weakly
  informative normal prior, which stops them drifting on the probit
  scale, and keeps their working-parameter variance at 1. Use
  `threshold_prior = "same"` as a sensitivity check.
- Binary traits carry little information per record. Check their
  summaries with
  [`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
  and run long chains; they mix more slowly than Gaussian traits.

## 3. Choosing what to report

| Question | Row |
|----|----|
| Does the trait share genetics with the composition at all? | `R2_genetic` |
| Which balances carry the shared genetics? | `rG_logratio_trait`, plus your own `logratios` |
| How does the trait relate to each percentage as measured? | `rG_prop_trait` (closure-shaped) |
| How heritable is the trait itself? | `h2_trait`, and `h2_obs_trait` for counts and binary traits |

## References

- de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016).
  General methods for evolutionary quantitative genetic inference from
  generalized mixed models. *Genetics* 204:1281-1294.
  [doi:10.1534/genetics.115.186536](https://doi.org/10.1534/genetics.115.186536)
- Hadfield JD (2010). MCMC methods for multi-response generalized linear
  mixed models: the MCMCglmm R package. *Journal of Statistical
  Software* 33(2):1-22.
  [doi:10.18637/jss.v033.i02](https://doi.org/10.18637/jss.v033.i02)
