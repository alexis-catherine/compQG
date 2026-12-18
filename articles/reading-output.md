# Reading the output

[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
turns a fitted model into heritabilities, genetic correlations and
variance shares of the parts and their log-ratios. This article goes
through every kind of row it can print, what each one estimates, and how
to get the numbers into your own tables and figures.

``` r

library(compQG)
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
truth <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                     h2 = 0.3, structure = "pleio")
dat <- simulate_comp(ped, truth)
dat$age <- round(runif(nrow(dat), 1, 8), 1)
parts <- c("neut", "lymph", "mono", "eos")

fit <- fit_comp_animal(dat, parts, ped, covariates = "age",
                       nitt = 23000, burnin = 3000, thin = 20)
s <- compQG(fit, seed = 1)
```

## 1. Two outputs, two purposes

- `summary(fit)` is MCMCglmm’s own summary on the ilr coordinate scale:
  DIC, the G and R matrices of the coordinates `z1`, `z2`, …, and the
  fixed effects with pMCMC. Use it to check the fit (convergence,
  effective sample sizes, the size and sign of fixed effects). Its
  variance components depend on the basis.
- `compQG(fit)` gives the results about the parts. Nothing in it depends
  on the basis unless you ask for coordinate rows with `coords = TRUE`.

``` r

summary(fit)
#>
#>  Iterations = 3001:22981
#>  Thinning interval  = 20
#>  Sample size  = 1000
#>
#>  DIC: 9278.68
#>
#>  G-structure:  ~us(trait):animal
#>
#>                        post.mean l-95% CI u-95% CI eff.samp
#> traitz1:traitz1.animal   0.13473  0.09796  0.17638    984.0
#> traitz2:traitz1.animal  -0.08475 -0.11808 -0.05805    269.2
#> traitz3:traitz1.animal   0.09819  0.05467  0.13669    495.8
#> traitz1:traitz2.animal  -0.08475 -0.11808 -0.05805    269.2
#> traitz2:traitz2.animal   0.12590  0.08206  0.17243    778.7
#> traitz3:traitz2.animal  -0.08832 -0.12560 -0.04549    279.1
#> traitz1:traitz3.animal   0.09819  0.05467  0.13669    495.8
#> traitz2:traitz3.animal  -0.08832 -0.12560 -0.04549    279.1
#> traitz3:traitz3.animal   0.20503  0.13863  0.27955   1000.0
#>
#>  R-structure:  ~us(trait):units
#>
#>                       post.mean  l-95% CI u-95% CI eff.samp
#> traitz1:traitz1.units   0.20430  0.176949  0.23358    830.4
#> traitz2:traitz1.units   0.06617  0.042971  0.08844    416.4
#> traitz3:traitz1.units   0.04309  0.011237  0.07239    508.0
#> traitz1:traitz2.units   0.06617  0.042971  0.08844    416.4
#> traitz2:traitz2.units   0.36158  0.316764  0.40077    934.9
#> traitz3:traitz2.units   0.02689 -0.008424  0.06164    413.6
#> traitz1:traitz3.units   0.04309  0.011237  0.07239    508.0
#> traitz2:traitz3.units   0.02689 -0.008424  0.06164    413.6
#> traitz3:traitz3.units   0.50438  0.448917  0.56431    863.5
#>
#>  Location effects: cbind(z1, z2, z3) ~ trait - 1 + trait:age
#>
#>              post.mean   l-95% CI   u-95% CI eff.samp  pMCMC
#> traitz1      1.1877290  1.1149680  1.2612732     1000 <0.001 ***
#> traitz2      1.0049802  0.9098014  1.0801951     1000 <0.001 ***
#> traitz3      0.8180411  0.7028557  0.9237332     1000 <0.001 ***
#> traitz1:age  0.0001456 -0.0134883  0.0121789     1000  0.984
#> traitz2:age -0.0129874 -0.0279263  0.0033761     1000  0.116
#> traitz3:age -0.0044488 -0.0232465  0.0148805     1000  0.626
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#>
#> ilr coordinates (traits): z1 = neut / lymph+mono+eos; z2 = lymph / mono+eos; z3 = mono / eos
```

The coordinate key at the end of `summary(fit)` says what each `z` is:
`z1 = neut / lymph+mono+eos` compares neutrophils with the geometric
mean of the other three.

## 2. The compQG() table

``` r

s
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> Covariates explain 0.03% to 0.15% of log-ratio variance.
#>
#> Range of h2 over all log-contrasts
#>  parameter estimate  lower upper ess
#>     h2_min   0.0946 0.0372 0.160 167
#>     h2_max   0.5586 0.4586 0.653 621
#>
#> Leading genetic axis: share of genetic variance, clr loadings
#>    parameter estimate  lower  upper ess
#>   gmax_share    0.742  0.646  0.820 284
#>   gmax[neut]    0.455  0.356  0.545 795
#>  gmax[lymph]   -0.555 -0.654 -0.430 605
#>   gmax[mono]    0.536  0.452  0.631 828
#>    gmax[eos]   -0.439 -0.559 -0.314 606
#>
#> Heritability of log-ratios
#>                parameter estimate  lower upper  ess
#>  h2_logratio[neut/lymph]    0.520 0.4243 0.617  566
#>   h2_logratio[neut/mono]    0.166 0.0958 0.238  231
#>    h2_logratio[neut/eos]    0.309 0.2206 0.409  525
#>  h2_logratio[lymph/mono]    0.371 0.2849 0.466  648
#>   h2_logratio[lymph/eos]    0.139 0.0662 0.218  210
#>    h2_logratio[mono/eos]    0.286 0.2042 0.378 1000
#>
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>                parameter estimate   lower  upper  ess
#>  VA_logratio[neut/lymph]    0.424  0.3172  0.524  596
#>   VA_logratio[neut/mono]    0.112  0.0649  0.167  233
#>    VA_logratio[neut/eos]    0.328  0.2216  0.453  564
#>  VA_logratio[lymph/mono]    0.443  0.3276  0.585  648
#>   VA_logratio[lymph/eos]    0.136  0.0681  0.223  205
#>    VA_logratio[mono/eos]    0.405  0.2773  0.559 1000
#>           CVA_prop[neut]   21.050 18.2506 23.839  795
#>          CVA_prop[lymph]   36.898 32.5993 41.264  579
#>           CVA_prop[mono]   28.562 23.0564 33.960  332
#>            CVA_prop[eos]   36.684 28.4100 44.365  275
#>
#> Variance share explained by covariates
#>                      parameter estimate    lower   upper  ess
#>  R2_fixed_logratio[neut/lymph] 0.000672 5.67e-09 0.00358 1000
#>   R2_fixed_logratio[neut/mono] 0.000307 1.08e-09 0.00237 1000
#>    R2_fixed_logratio[neut/eos] 0.000422 1.30e-09 0.00299  896
#>  R2_fixed_logratio[lymph/mono] 0.000664 1.30e-08 0.00378 1000
#>   R2_fixed_logratio[lymph/eos] 0.001550 9.19e-09 0.00630 1000
#>    R2_fixed_logratio[mono/eos] 0.000305 4.34e-09 0.00274  789
#>
#> Heritability of proportions
#>       parameter estimate lower upper ess
#>   h2_prop[neut]    0.414 0.321 0.502 765
#>  h2_prop[lymph]    0.468 0.370 0.555 554
#>   h2_prop[mono]    0.188 0.123 0.259 411
#>    h2_prop[eos]    0.158 0.097 0.224 277
#>
#> Genetic correlations of proportions (shaped by the unit sum)
#>            parameter estimate    lower  upper ess
#>  rG_prop[neut/lymph]   -0.928 -0.96921 -0.884 229
#>   rG_prop[neut/mono]    0.260 -0.00177  0.464 287
#>    rG_prop[neut/eos]   -0.575 -0.76513 -0.397 385
#>  rG_prop[lymph/mono]   -0.572 -0.74381 -0.405 452
#>   rG_prop[lymph/eos]    0.578  0.35250  0.775 279
#>    rG_prop[mono/eos]   -0.551 -0.76646 -0.297 198
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

Every row gives the posterior median (`estimate`), the 95% highest
posterior density interval (`lower`, `upper`; change it with `prob =`)
and the effective sample size (`ess`). The table is a data frame, so
filter it like any other:

``` r

s[grepl("^h2_prop", s$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Heritability of proportions
#>       parameter estimate lower upper ess
#>   h2_prop[neut]    0.414 0.321 0.502 765
#>  h2_prop[lymph]    0.468 0.370 0.555 554
#>   h2_prop[mono]    0.188 0.123 0.259 411
#>    h2_prop[eos]    0.158 0.097 0.224 277
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

### Every row, by section

| Row | Meaning | Scale |
|----|----|----|
| `h2_min`, `h2_max` | Least and most heritable log-contrast. Every log-ratio of parts or groups of parts lies between them. Read them as a range. | log-ratio |
| `gmax_share` | Share of the genetic variance along the leading genetic axis | log-ratio |
| `gmax[part]` | Loadings of that axis on each part’s centred log-ratio. Parts with the same sign shift together genetically, relative to the rest. | clr |
| `h2_logratio[a/b]` | Heritability of log(a / b) | log-ratio |
| `h2_total_logratio[a/b]` | With `maternal = TRUE`: total heritability, (V_A + 0.5 V_M) / V_P | log-ratio |
| `VA_logratio[a/b]` | Additive genetic variance of log(a / b). A log-ratio is on the log scale, so this is already mean-standardised: an evolvability (Houle 1992). With `age`, one per age | log-ratio |
| `prop_<effect>_logratio[a/b]` | With `random`, `repeated` or `maternal`: share of each log-ratio’s variance due to that effect | log-ratio |
| `R2_fixed_logratio[a/b]` | With `covariates`: share of each log-ratio’s variance explained by them | log-ratio |
| `h2_prop[part]` | Heritability of the part’s proportion | proportion |
| `CVA_prop[part]` | Coefficient of additive genetic variation of the part’s proportion, 100 sqrt(V_A) / mean, in percent | proportion |
| `rG_prop[a/b]` | Genetic correlation between two proportions, including the part forced by the unit sum | proportion |
| `rG_logratio[a/c ~ b/c]` | With `logratios =`: genetic correlation between two log-ratios you named | log-ratio |
| `h2_coord[...]`, `rG_coord[... ~ ...]` | With `coords = TRUE`: heritability of each ilr coordinate and their genetic correlations (basis-dependent) | coordinate |
| `F:...`, `rG_F_M[a/b]` | With `by`: each summary per group, and genetic correlation of each log-ratio between groups | as above |
| `age=t:...`, `rG_age=a_age=b[a/b]` | With `age`: each summary at age t, and the genetic correlation of a log-ratio between two ages | as above |
| `h2_trait[x]`, `R2_genetic[x]`, `rG_prop_trait[x ~ part]`, `rG_logratio_trait[x ~ a/b]`, `rG_traits[x ~ y]` | With `traits`: see [`vignette("outside-traits")`](https://alexisgarretson.com/compQG/articles/outside-traits.md) | latent |
| `h2_obs_trait[x]`, `mean_obs_trait[x]` | With `observed = TRUE`: outside traits on the measured scale | observed |

## 3. Log-ratio and proportion scales

Both scales describe real traits; they are different traits.

`h2_logratio[a/b]` is the heritability of the balance between a and b.
It is free of the unit sum, the same in every study that measured a and
b whatever else was measured, and what the model estimates directly.
`h2_prop[part]` is the heritability of the part’s share of the total as
measured, which is what a breeder selecting on fat percentage would use.

They can disagree, most of all for rare parts. A part that makes up 5%
of the total has little room to vary in absolute terms, so its
proportion can have low heritability even when every log-ratio involving
it is heritable. Here `eos` is the rare part:

``` r

s[grepl("eos", s$parameter) & grepl("^h2_", s$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Heritability of log-ratios
#>               parameter estimate  lower upper  ess
#>   h2_logratio[neut/eos]    0.309 0.2206 0.409  525
#>  h2_logratio[lymph/eos]    0.139 0.0662 0.218  210
#>   h2_logratio[mono/eos]    0.286 0.2042 0.378 1000
#>
#> Heritability of proportions
#>     parameter estimate lower upper ess
#>  h2_prop[eos]    0.158 0.097 0.224 277
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

Report the scale that matches your biological question, and say which it
is.

### How the proportion scale is computed

For every posterior draw,
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
pushes the genetic and residual distributions of the ilr coordinates
through the inverse transform, using Monte Carlo integration with `n_mc`
draws (default 5,000). That is why these rows print the seed: pass
`seed =` to reproduce them exactly. The faster `prop_method = "delta"`
uses a first-order approximation, which can be far off for rare parts;
keep `"exact"` for results you report.

You can run the same map yourself with
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.html),
for example at the posterior mean. MCMCglmm stores each covariance
matrix column by column in `fit$model$VCV`, first the k x k genetic
matrix and then the residual matrix, with k = D - 1 coordinates:

``` r

k <- ncol(fit$basis)
V <- colMeans(fit$model$VCV)
VA <- matrix(V[seq_len(k^2)], k, k)
VR <- matrix(V[k^2 + seq_len(k^2)], k, k)
mu <- colMeans(fit$model$Sol[, seq_len(k)])
set.seed(3)
round(comp_to_proportion(mu, VA, VR, fit$basis)$h2, 3)
#>  neut lymph  mono   eos
#> 0.418 0.469 0.190 0.159
```

That is one plug-in value per part, at the intercept rather than
averaged over records.
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
applies the map to every draw and averages over the fixed-effect
predictions of the records, which is what gives its intervals. With
extra random effects, `by` or outside traits, the layout of `VCV`
changes; use `fit$components` and `fit$dims` to find each block, or let
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) do
it.

## 4. Genetic correlations and closure

`rG_prop[a/b]` is the genetic correlation between the two proportions as
measured. Part of it is forced: across all parts, the genetic
covariances of one part with the others sum to minus its own genetic
variance, so some correlations must be negative even if the underlying
amounts share no genes at all. In this simulation, neutrophils and
lymphocytes together are 80% of the total, so their proportions are
almost perfectly negatively correlated (`rG_prop[neut/lymph]` near -0.9)
for that reason alone.

A genetic correlation between two single parts that is free of closure
cannot be estimated from relative data. What can be estimated is the
genetic correlation between log-ratios, for example each cell type
against a common reference. Name them with `logratios`; `+` forms the
geometric mean of a group:

``` r

s_lr <- compQG(fit, seed = 1,
               logratios = c("neut/lymph", "mono/lymph", "eos/lymph",
                             "neut+mono+eos/lymph"))
s_lr[grepl("^rG_logratio|^h2_logratio\\[neut\\+", s_lr$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Named log-ratios
#>                                      parameter estimate  lower upper ess
#>               h2_logratio[neut+mono+eos/lymph]    0.373 0.2845 0.467 686
#>           rG_logratio[neut/lymph ~ mono/lymph]    0.873 0.8004 0.927 249
#>            rG_logratio[neut/lymph ~ eos/lymph]    0.482 0.2541 0.693 419
#>  rG_logratio[neut/lymph ~ neut+mono+eos/lymph]    0.958 0.9276 0.982 178
#>            rG_logratio[mono/lymph ~ eos/lymph]    0.353 0.0794 0.603 724
#>  rG_logratio[mono/lymph ~ neut+mono+eos/lymph]    0.928 0.8873 0.961 423
#>   rG_logratio[eos/lymph ~ neut+mono+eos/lymph]    0.625 0.4401 0.794 862
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

`rG_logratio[neut/lymph ~ mono/lymph]` is positive when genes that raise
neutrophils relative to lymphocytes also raise monocytes relative to
lymphocytes. Because both share the denominator, part of it reflects
genetic variance in the reference part itself, so choose the reference
with care, or use balances
([`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md)).

Log-ratios already among the pairwise `h2_logratio` rows are not
repeated.

## 5. Covariates and the fixed-effect share

By default heritabilities are conditional on the fixed effects: variance
explained by covariates is left out of the phenotypic variance, as in a
standard animal model. A model with covariates also reports
`R2_fixed_logratio[a/b]`, the share of each log-ratio’s variance
explained by the covariates (a marginal R-squared, Nakagawa and
Schielzeth 2013). The first lines of the printed table say how much that
matters:

``` r

s[grepl("^R2_fixed", s$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> Covariates explain 0.03% to 0.15% of log-ratio variance.
#>
#> Variance share explained by covariates
#>                      parameter estimate    lower   upper  ess
#>  R2_fixed_logratio[neut/lymph] 0.000672 5.67e-09 0.00358 1000
#>   R2_fixed_logratio[neut/mono] 0.000307 1.08e-09 0.00237 1000
#>    R2_fixed_logratio[neut/eos] 0.000422 1.30e-09 0.00299  896
#>  R2_fixed_logratio[lymph/mono] 0.000664 1.30e-08 0.00378 1000
#>   R2_fixed_logratio[lymph/eos] 0.001550 9.19e-09 0.00630 1000
#>    R2_fixed_logratio[mono/eos] 0.000305 4.34e-09 0.00274  789
#>
#> Monte Carlo seed: 1
```

To count fixed-effect variance in the phenotypic variance instead, use
`fixed_variance = "include"`. Each log-ratio heritability then drops by
exactly the factor (1 - R2_fixed):

``` r

s_in <- compQG(fit, seed = 1, fixed_variance = "include")
lr <- grepl("^h2_logratio", s$parameter)
data.frame(parameter = s$parameter[lr],
           conditional = round(s$estimate[lr], 3),
           including_age = round(s_in$estimate[lr], 3))
#>                 parameter conditional including_age
#> 1 h2_logratio[neut/lymph]       0.520         0.520
#> 2  h2_logratio[neut/mono]       0.166         0.166
#> 3   h2_logratio[neut/eos]       0.309         0.309
#> 4 h2_logratio[lymph/mono]       0.371         0.370
#> 5  h2_logratio[lymph/eos]       0.139         0.138
#> 6   h2_logratio[mono/eos]       0.286         0.286
```

Age has no real effect in these data, so the two agree. With a strong
covariate, such as days in milk for milk composition, they can differ a
lot; say which one you report. With `by`, the variance between group
means is never included, because each group is summarised separately.

## 6. Effective sample sizes and intervals

The `ess` column is the effective sample size of each summary’s
posterior draws. Summaries are non-linear functions of the variance
components, so their ESS can be well below that of any single component:
`h2_min` and `gmax_share` usually mix most slowly.
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
warns when any ESS is below 400. Small ESS make the interval ends
unstable; run longer and thin more (see
[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md)).

Intervals are highest posterior density (HPD) intervals. For bounded
summaries near a bound, such as a heritability near 0, the HPD interval
includes the bound where an equal-tailed interval would not.

## 7. Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws forest
plots, one panel per section. Pick panels with `sections`, using the
section names: `"range"`, `"gmax"`, `"logratio"`, `"total"`, `"other"`,
`"fixed"`, `"h2_prop"`, `"rG_prop"`, `"cross"`, `"trait_h2"`,
`"trait_lr"` and so on.

``` r

plot(s, sections = c("logratio", "h2_prop", "rG_prop"))
```

![plot of chunk plot-forest](figures/reading-output-plot-forest-1.png)

`type = "gmax"` draws the loadings of the leading genetic axis:

``` r

plot(s, type = "gmax")
```

![plot of chunk plot-gmax](figures/reading-output-plot-gmax-1.png)

`type = "partition"` stacks each log-ratio’s variance into genetic,
other random effects, fixed effects (with `fixed_variance = "include"`)
and residual:

``` r

plot(s_in, type = "partition")
```

![plot of chunk
plot-partition](figures/reading-output-plot-partition-1.png)

`type = "age"` draws summaries against age for random regression models
([`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md)).
`plot(fit)` runs
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
first and passes its arguments, such as `seed`, through;
`plot(fit, type = "trace")` draws MCMC traces. Colours come from the
Okabe-Ito palette, which stays readable with colour blindness.

## 8. Tidy output and the full posterior

For ggplot2 or your own tables,
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html) (or
`broom::tidy()`) returns one row per summary with `term`, `estimate`,
`conf.low`, `conf.high`, `ess`, `section` and, in a `by` model, `group`:

``` r

head(generics::tidy(s))
#> # A tibble: 6 x 7
#>   term                    estimate conf.low conf.high   ess section  group
#>   <chr>                      <dbl>    <dbl>     <dbl> <dbl> <chr>    <chr>
#> 1 h2_min                    0.0946   0.0372     0.160  167. range    <NA>
#> 2 h2_max                    0.559    0.459      0.653  621. range    <NA>
#> 3 gmax_share                0.742    0.646      0.820  284. gmax     <NA>
#> 4 h2_logratio[neut/lymph]   0.520    0.424      0.617  566. logratio <NA>
#> 5 h2_logratio[neut/mono]    0.166    0.0958     0.238  231. logratio <NA>
#> 6 h2_logratio[neut/eos]     0.309    0.221      0.409  525. logratio <NA>
```

[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md)
returns every posterior draw of every summary as a
[`coda::mcmc`](https://rdrr.io/pkg/coda/man/mcmc.html) object, for
posterior probabilities, differences between summaries, or custom
intervals:

``` r

post <- comp_posterior(fit, seed = 1, n_draws = 500)
dim(post)
#> [1] 500  39
# Posterior probability that log(neut/lymph) is more heritable than
# log(mono/eos):
mean(post[, "h2_logratio[neut/lymph]"] > post[, "h2_logratio[mono/eos]"])
#> [1] 1
```

`n_draws` uses a subset of the draws, evenly spaced, which is handy for
quick looks; `cores` spreads the work over several processes without
changing the result.

## References

- Houle D (1992). Comparing evolvability and variability of quantitative
  traits. *Genetics* 130: 195-204.
- Nakagawa S, Schielzeth H (2013). A general and simple method for
  obtaining R² from generalized linear mixed-effects models. *Methods in
  Ecology and Evolution* 4:133-142.
  [doi:10.1111/j.2041-210x.2012.00261.x](https://doi.org/10.1111/j.2041-210x.2012.00261.x)
