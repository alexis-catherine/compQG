# MCMCglmm summary of a compositional animal model

Exactly what [`summary()`](https://rdrr.io/r/base/summary.html) gives
for the underlying MCMCglmm model (DIC, variance components and fixed
effects, with intervals, effective sample sizes and pMCMC), followed by
a key to the coordinates. For heritabilities and genetic correlations of
the parts, use
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).

## Usage

``` r
# S3 method for class 'comp_animal'
summary(object, ...)
```

## Arguments

- object:

  A `comp_animal` object.

- ...:

  Passed to MCMCglmm's summary method.

## Value

MCMCglmm's summary object, with the coordinate key in
`attr(x, "coord_key")`.

## Reading the output

The model is not fitted to the parts themselves. A composition with `D`
parts is mapped to `D - 1` isometric log-ratio (ilr) coordinates, and
MCMCglmm models those. In its output they are the "traits" `z1`, `z2`,
..., so a row such as `traitz1:traitz2.animal` is the genetic covariance
between coordinates 1 and 2, and `traitz1` in the location effects is
the mean of coordinate 1.

Each coordinate is a contrast between groups of parts, not a single
part. The key printed at the end says which:
`z1 = neut / lymph+mono+eos` means that `z1` compares neutrophils with
the geometric mean of the other three parts (on the log scale, suitably
scaled). With the default pivot basis, coordinate `j` contrasts part `j`
with all the parts after it in `parts`, so the coordinates change if you
reorder the parts; with
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html)
they are the balances you chose.

That is why these numbers depend on the basis, while everything
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports (heritabilities of log-ratios and proportions, genetic
correlations, g_max) does not. Use this summary to check the fit itself:
convergence, effective sample sizes, and the size and sign of fixed
effects. Outside traits fitted with `traits =` appear under their own
names after the coordinates, centred and rescaled (see
`fit$trait_scaling`).

## See also

Other results:
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md),
[`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md),
[`plot.comp_animal()`](https://alexisgarretson.com/compQG/reference/plot.comp_animal.md),
[`tidy.comp_animal()`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
summary(fit)
#> 
#>  Iterations = 501:1496
#>  Thinning interval  = 5
#>  Sample size  = 200 
#> 
#>  DIC: 1797.224 
#> 
#>  G-structure:  ~us(trait):animal
#> 
#>                        post.mean   l-95% CI u-95% CI eff.samp
#> traitz1:traitz1.animal  0.156231  7.049e-02  0.24283   135.56
#> traitz2:traitz1.animal -0.002795 -7.051e-02  0.06317    40.24
#> traitz3:traitz1.animal -0.003574 -6.534e-02  0.07841    31.69
#> traitz1:traitz2.animal -0.002795 -7.051e-02  0.06317    40.24
#> traitz2:traitz2.animal  0.194487  8.215e-02  0.34013    46.65
#> traitz3:traitz2.animal  0.044172 -5.200e-02  0.14195    16.42
#> traitz1:traitz3.animal -0.003574 -6.534e-02  0.07841    31.69
#> traitz2:traitz3.animal  0.044172 -5.200e-02  0.14195    16.42
#> traitz3:traitz3.animal  0.135675  3.463e-05  0.29069    57.45
#> 
#>  R-structure:  ~us(trait):units
#> 
#>                       post.mean  l-95% CI u-95% CI eff.samp
#> traitz1:traitz1.units   0.24671  0.177338  0.32045    60.55
#> traitz2:traitz1.units   0.05131 -0.005606  0.11262    69.35
#> traitz3:traitz1.units   0.01073 -0.060536  0.07986    63.46
#> traitz1:traitz2.units   0.05131 -0.005606  0.11262    69.35
#> traitz2:traitz2.units   0.31107  0.204148  0.40981   104.21
#> traitz3:traitz2.units   0.01093 -0.069562  0.09081    28.63
#> traitz1:traitz3.units   0.01073 -0.060536  0.07986    63.46
#> traitz2:traitz3.units   0.01093 -0.069562  0.09081    28.63
#> traitz3:traitz3.units   0.56234  0.398033  0.71882    73.40
#> 
#>  Location effects: cbind(z1, z2, z3) ~ trait - 1 
#> 
#>         post.mean l-95% CI u-95% CI eff.samp  pMCMC   
#> traitz1    0.9762   0.8673   1.0865      200 <0.005 **
#> traitz2    0.9039   0.7928   1.0270      200 <0.005 **
#> traitz3    1.0061   0.8921   1.1542      200 <0.005 **
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> ilr coordinates (traits): z1 = p1 / p2+p3+p4; z2 = p2 / p3+p4; z3 = p3 / p4
```
