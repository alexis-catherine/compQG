# Posterior distribution of compositional genetic summaries

Computes every summary reported by
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) for
each posterior draw of a
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
model. The rows are listed under Value in
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) and
explained in
[`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md).

## Usage

``` r
comp_posterior(
  fit,
  prop_method = c("exact", "delta"),
  n_draws = NULL,
  n_mc = 5000,
  seed = NULL,
  fixed_variance = c("exclude", "include"),
  coords = FALSE,
  logratios = NULL,
  observed = FALSE,
  ages = NULL,
  cores = getOption("mc.cores", 1L)
)
```

## Arguments

- fit:

  A `comp_animal` object.

- prop_method:

  Back-transformation to the proportion scale: `"exact"` (Monte Carlo)
  or `"delta"` (first order; poor for rare parts).

- n_draws:

  Number of evenly spaced posterior draws to use. Default: all.

- n_mc:

  Monte Carlo draws per posterior draw for `"exact"`.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result as
  `seed`. The session's random numbers are not changed.

- fixed_variance:

  `"exclude"` for heritabilities conditional on the fixed effects, or
  `"include"` to count fixed-effect variance in the phenotypic variance.
  With covariates, `R2_fixed_logratio[a/b]` gives the share either way
  (Nakagawa and Schielzeth 2013).

- coords:

  If `TRUE`, add the heritability of each ilr coordinate,
  `h2_coord[...]`, and their genetic correlations, `rG_coord[...]`.
  These depend on the basis; use a basis from
  [`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html).

- logratios:

  Log-ratios to add, such as `c("fat/water", "fat+prot/lcts")`, where
  `+` takes a geometric mean. Adds their heritabilities and pairwise
  genetic correlations, `rG_logratio[...]`.

- observed:

  If `TRUE`, add Poisson and binary threshold traits on the observed
  scale with QGglmm (de Villemereuil et al. 2016): `h2_obs_trait[x]` and
  `mean_obs_trait[x]`.

- ages:

  For random regression fits, the ages at which to report every summary.
  Default: each distinct age if there are at most eight, otherwise six
  evenly spaced ages.

- cores:

  Number of forked processes for the loop over draws (one on Windows).
  Results do not depend on it.

## Value

A [coda::mcmc](https://rdrr.io/pkg/coda/man/mcmc.html) object with one
row per posterior draw used and one column per summary, named as in
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).
The seed is in `attr(x, "seed")`; `prop_method`, `fixed_variance` and,
for random regression, `ages` are attributes too.

## Details

The phenotypic variance is the sum of the variance components. With
covariates, the proportion-scale summaries average over the records'
fixed-effect predictions. Only `coords` summaries depend on the basis.

## References

de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
methods for evolutionary quantitative genetic inference from generalized
mixed models. Genetics 204:1281-1294.
[doi:10.1534/genetics.115.186536](https://doi.org/10.1534/genetics.115.186536)

Nakagawa S, Schielzeth H (2013). A general and simple method for
obtaining R2 from generalized linear mixed-effects models. Methods in
Ecology and Evolution 4:133-142.
[doi:10.1111/j.2041-210x.2012.00261.x](https://doi.org/10.1111/j.2041-210x.2012.00261.x)

## See also

[`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md),
which explains every summary.

Other results:
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
[`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md),
[`plot.comp_animal()`](https://alexisgarretson.com/compQG/reference/plot.comp_animal.md),
[`summary.comp_animal()`](https://alexisgarretson.com/compQG/reference/summary.comp_animal.md),
[`tidy.comp_animal()`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
post <- comp_posterior(fit, prop_method = "delta", seed = 1)
dim(post)
#> [1] 200  33
# Posterior probability that log(p1/p2) is more heritable than log(p3/p4)
mean(post[, "h2_logratio[p1/p2]"] > post[, "h2_logratio[p3/p4]"])
#> [1] 0.925
```
