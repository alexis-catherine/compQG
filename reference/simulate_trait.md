# Simulate an outside trait that shares genetics with a composition

Adds a trait, such as body mass index, to data from
[`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md).
Its genetic value is part composition and part its own: a share
`R2_genetic` of its genetic variance comes from the genetic value of one
log-ratio of the composition, the rest from genes of its own. The true
values of the summaries that
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports for the trait are attached, so a fit can be checked against
them.

## Usage

``` r
simulate_trait(
  data,
  pedigree,
  name = "x",
  h2 = 0.4,
  R2_genetic = 0.5,
  logratio = NULL,
  family = c("gaussian", "poisson", "threshold"),
  mean = 0,
  var = 1,
  prevalence = 0.3
)
```

## Arguments

- data:

  Output of
  [`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md).

- pedigree:

  The pedigree used to simulate `data`.

- name:

  Name of the new column.

- h2:

  Heritability of the trait (latent scale for non-Gaussian families).

- R2_genetic:

  Share of the trait's genetic variance explained by the composition's
  genetic values, between 0 and 1.

- logratio:

  The log-ratio carrying that shared genetic variance, such as
  `"neut/lymph"` (default: the first two parts). Its genetic correlation
  with the trait is `sqrt(R2_genetic)`.

- family:

  `"gaussian"`, `"poisson"` or `"threshold"`.

- mean, var:

  Mean and total (latent) variance of the trait.

- prevalence:

  Share of 1s for `"threshold"`.

## Value

`data` with the new column. The true values are in
`attr(x, "trait_truth")`, named as in
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
output. For Poisson and threshold traits, and when QGglmm is installed,
they include the observed-scale `h2_obs_trait` and `mean_obs_trait`.

## Details

For `"poisson"` the trait is a count whose log-mean is the latent value;
for `"threshold"` it is 1 when the latent value exceeds the threshold
that gives `prevalence`. In both cases `h2` and the truths are on the
latent scale, with latent residual variance `var * (1 - h2)`.

## See also

Other simulation:
[`comp_params()`](https://alexisgarretson.com/compQG/reference/comp_params.md),
[`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md),
[`simulate_pedigree()`](https://alexisgarretson.com/compQG/reference/simulate_pedigree.md)

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
dat <- simulate_trait(dat, ped, name = "bmi", mean = 25, var = 9,
                      logratio = "p1/p2")
attr(dat, "trait_truth")
#>                  h2_trait[bmi]                R2_genetic[bmi] 
#>                   4.000000e-01                   5.000000e-01 
#>        rG_prop_trait[bmi ~ p1]        rG_prop_trait[bmi ~ p2] 
#>                   6.286692e-01                  -6.635037e-01 
#>        rG_prop_trait[bmi ~ p3]        rG_prop_trait[bmi ~ p4] 
#>                  -1.862370e-02                  -1.864454e-02 
#> rG_logratio_trait[bmi ~ p1/p2] rG_logratio_trait[bmi ~ p1/p3] 
#>                   7.071068e-01                   3.079336e-01 
#> rG_logratio_trait[bmi ~ p1/p4] rG_logratio_trait[bmi ~ p2/p3] 
#>                   3.299560e-01                  -3.756714e-01 
#> rG_logratio_trait[bmi ~ p2/p4] rG_logratio_trait[bmi ~ p3/p4] 
#>                  -3.991732e-01                   9.855322e-18 
```
