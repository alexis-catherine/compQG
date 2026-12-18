# Get started with compQG

`compQG` estimates heritabilities and genetic correlations of
compositional traits: parts of a whole, such as white blood cell
proportions, milk composition or microbiome relative abundances. It maps
the parts to isometric log-ratio (ilr) coordinates, fits a multivariate
animal model to them with MCMCglmm, and reports the results on two
scales that do not depend on how the coordinates were chosen:

- log-ratios between parts, such as the heritability of log(neutrophils
  / lymphocytes);
- proportions, such as the heritability of the neutrophil share itself.

This article runs a complete analysis in five steps. The other articles
go deeper; they are listed at the end.

## Install

``` r

# install.packages("remotes")
remotes::install_github("alexis-catherine/compQG")
```

``` r

library(compQG)
```

## 1. Data

The data are one row per record, with an id column and one column per
part (proportions, percentages or counts; each row is rescaled to sum to
one), and a pedigree of id, dam and sire, with unknown parents as `NA`
or `0`.

Here we simulate both, with known true values.
[`comp_params()`](https://alexisgarretson.com/compQG/reference/comp_params.md)
sets the genetic parameters of a four-part composition in which
eosinophils are rare (5% of the total).

``` r

set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
truth <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                     h2 = 0.3, structure = "pleio")
dat <- simulate_comp(ped, truth)
head(dat)
#>   animal      neut     lymph       mono        eos
#> 1   g0_1 0.3801276 0.3662674 0.06533082 0.18827409
#> 2   g0_2 0.5733391 0.2725413 0.13057977 0.02353979
#> 3   g0_3 0.3898466 0.3185243 0.26166022 0.02996887
#> 4   g0_4 0.5233933 0.2648924 0.14943200 0.06228226
#> 5   g0_5 0.3628148 0.3934008 0.08263991 0.16114454
#> 6   g0_6 0.6147236 0.1575977 0.19041602 0.03726268
head(ped)
#>   animal  dam sire gen
#> 1   g0_1 <NA> <NA>   0
#> 2   g0_2 <NA> <NA>   0
#> 3   g0_3 <NA> <NA>   0
#> 4   g0_4 <NA> <NA>   0
#> 5   g0_5 <NA> <NA>   0
#> 6   g0_6 <NA> <NA>   0
```

## 2. Fit

[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
takes the data, the names of the part columns and the pedigree. It
builds the multivariate MCMCglmm model for you.

``` r

parts <- c("neut", "lymph", "mono", "eos")
fit <- fit_comp_animal(dat, parts = parts, pedigree = ped,
                       nitt = 43000, burnin = 3000, thin = 40)
fit
#> Compositional animal model (ilr scale, MCMCglmm)
#>   Parts (4): neut, lymph, mono, eos
#>   Records: 1600 on 1600 individuals
#>   Variance components: animal, units
#>   Posterior draws kept: 1000
```

This chain keeps 1,000 draws and took about two minutes on a laptop. For
results you report, run longer, for example
`nitt = 203000, burnin = 3000, thin = 200`, and see
[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md).

## 3. Check convergence

[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
runs the usual checks. Its verdict comes first; printing the whole
object also shows every effective sample size, autocorrelation and
Heidelberger-Welch test.

``` r

d <- comp_diagnostics(fit)
d$verdict
#>                               check   value                  worst threshold
#> 1    Smallest effective sample size 443.000 traitz2:traitz3.animal    >= 400
#> 2     Largest lag-1 autocorrelation   0.255 traitz2:traitz3.animal    <= 0.1
#> 3 Heidelberger-Welch failures (VCV)   0.000                                0
#>   status
#> 1     ok
#> 2  CHECK
#> 3     ok
```

Here the autocorrelation between kept draws is above 0.1 for one genetic
covariance, so a run for publication would thin more.

## 4. Results

[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
gives every summary with its posterior median, 95% credible interval and
effective sample size, grouped into labelled sections:

``` r

s <- compQG(fit, seed = 1)
s
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Range of h2 over all log-contrasts
#>  parameter estimate lower upper ess
#>     h2_min    0.102 0.043 0.162 356
#>     h2_max    0.557 0.464 0.653 844
#>
#> Leading genetic axis: share of genetic variance, clr loadings
#>    parameter estimate  lower  upper  ess
#>   gmax_share    0.737  0.649  0.830  331
#>   gmax[neut]    0.456  0.364  0.537 1000
#>  gmax[lymph]   -0.558 -0.653 -0.452 1000
#>   gmax[mono]    0.536  0.449  0.610 1000
#>    gmax[eos]   -0.436 -0.545 -0.319 1000
#>
#> Heritability of log-ratios
#>                parameter estimate  lower upper  ess
#>  h2_logratio[neut/lymph]    0.524 0.4309 0.622 1000
#>   h2_logratio[neut/mono]    0.169 0.0979 0.241  516
#>    h2_logratio[neut/eos]    0.314 0.2282 0.399  741
#>  h2_logratio[lymph/mono]    0.378 0.2857 0.461 1000
#>   h2_logratio[lymph/eos]    0.145 0.0763 0.230  304
#>    h2_logratio[mono/eos]    0.284 0.2010 0.374  760
#>
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>                parameter estimate   lower  upper  ess
#>  VA_logratio[neut/lymph]    0.425  0.3238  0.525 1000
#>   VA_logratio[neut/mono]    0.114  0.0647  0.166  528
#>    VA_logratio[neut/eos]    0.335  0.2218  0.429  762
#>  VA_logratio[lymph/mono]    0.450  0.3240  0.572 1000
#>   VA_logratio[lymph/eos]    0.142  0.0665  0.222  298
#>    VA_logratio[mono/eos]    0.401  0.2706  0.556  771
#>           CVA_prop[neut]   21.060 18.2983 23.950 1176
#>          CVA_prop[lymph]   36.954 32.7157 41.225 1000
#>           CVA_prop[mono]   28.905 23.1414 33.707  764
#>            CVA_prop[eos]   36.974 29.9942 44.648  466
#>
#> Heritability of proportions
#>       parameter estimate lower upper  ess
#>   h2_prop[neut]    0.413 0.324 0.503 1155
#>  h2_prop[lymph]    0.470 0.372 0.560 1000
#>   h2_prop[mono]    0.192 0.121 0.254  589
#>    h2_prop[eos]    0.161 0.108 0.229  460
#>
#> Genetic correlations of proportions (shaped by the unit sum)
#>            parameter estimate  lower  upper ess
#>  rG_prop[neut/lymph]   -0.924 -0.958 -0.873 486
#>   rG_prop[neut/mono]    0.258  0.025  0.493 502
#>    rG_prop[neut/eos]   -0.584 -0.748 -0.376 382
#>  rG_prop[lymph/mono]   -0.578 -0.739 -0.409 829
#>   rG_prop[lymph/eos]    0.557  0.318  0.747 314
#>    rG_prop[mono/eos]   -0.524 -0.759 -0.256 429
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

The most used rows are:

- `h2_logratio[a/b]`: heritability of log(a / b).
- `h2_prop[part]`: heritability of that part’s proportion.
- `rG_prop[a/b]`: genetic correlation between two proportions. Part of
  it is forced by the unit sum; see
  [`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md).
- `h2_min`, `h2_max`: the least and most heritable log-contrast.

Because the data are simulated, we can compare with the truth:

``` r

round(comp_to_proportion(truth$mu, truth$VA, truth$VR, truth$basis)$h2, 2)
#>  neut lymph  mono   eos
#>  0.40  0.46  0.20  0.15
```

## 5. Plot

``` r

plot(s, sections = c("logratio", "h2_prop", "rG_prop"))
```

![plot of chunk plot](figures/compQG-plot-1.png)

`summary(fit)` shows MCMCglmm’s own summary of the model on the ilr
coordinate scale (the “traits” `z1`, `z2`, `z3`); use it to check the
fit, and
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) for
results about the parts.

## Where next

| Article | Read it when you want to |
|----|----|
| [`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html) | understand closure, log-ratios, ilr coordinates and why the basis does not matter |
| [`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md) | interpret every row of [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md), the two scales, and the closure-free genetic correlations |
| [`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md) | choose your own balances and report their heritabilities |
| [`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md) | choose a prior, check convergence and decide how long to run |
| [`vignette("model-extensions")`](https://alexisgarretson.com/compQG/articles/model-extensions.md) | add covariates, random effects, sexes and maternal effects |
| [`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md) | analyse repeated records: repeatability, and random regression on age |
| [`vignette("outside-traits")`](https://alexisgarretson.com/compQG/articles/outside-traits.md) | relate the composition to another trait, including counts and binary traits |
| [`vignette("case-study")`](https://alexisgarretson.com/compQG/articles/case-study.md) | follow a realistic analysis of milk composition from start to finish |
| [`vignette("troubleshooting")`](https://alexisgarretson.com/compQG/articles/troubleshooting.md) | fix an error or a warning |
