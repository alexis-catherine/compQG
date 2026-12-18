# Fit a compositional animal model

Transforms the parts to ilr coordinates and fits a multivariate animal
model to them with
[`MCMCglmm::MCMCglmm()`](https://rdrr.io/pkg/MCMCglmm/man/MCMCglmm.html).

## Usage

``` r
fit_comp_animal(
  data,
  parts,
  pedigree = NULL,
  id = "animal",
  covariates = NULL,
  random = NULL,
  by = NULL,
  repeated = FALSE,
  maternal = FALSE,
  age = NULL,
  age_order = 1,
  age_breaks = NULL,
  age_bin = NULL,
  age_mean_order = NULL,
  basis = NULL,
  traits = NULL,
  trait_family = "gaussian",
  drop_incomplete = FALSE,
  scale_covariates = FALSE,
  by_genetic = c("full", "shared"),
  random_structure = c("us", "idv"),
  threshold_prior = c("probit", "same"),
  prune = FALSE,
  relmat = NULL,
  prior = c("px", "iw", "px_wide"),
  nitt = 13000,
  burnin = 3000,
  thin = 10,
  progress = interactive() && !isTRUE(getOption("knitr.in.progress")),
  verbose = FALSE,
  ...
)
```

## Arguments

- data:

  Data frame with one row per record.

- parts:

  Columns of `data` holding the composition (proportions, percentages or
  counts). Rows are rescaled to sum to 1, with a warning giving the
  range of row sums. List every part, including any remainder such as
  water in milk. At least three parts are needed. Zeros are an error;
  see
  [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html).
  Parts that are proportional to each other (the same log-ratio in every
  record) are an error too: merge them or keep one.

- pedigree:

  Data frame of id, dam and sire. Columns named `dam` and `sire` are
  found by name; otherwise the first three columns are used. Unknown
  parents are `0`, `""` or `NA`. Missing founders are added and the
  pedigree is sorted. Leave `NULL` when you give `relmat`.

- id:

  Column of `data` holding the individual ids.

- covariates:

  Columns of `data` to fit as fixed effects, with one coefficient per
  ilr coordinate.

- random:

  Columns of `data` to fit as extra random effects (batch, cage, litter,
  dam). They are not linked to the pedigree.

- by:

  Column of `data`, usually sex, splitting records into groups with
  their own genetic and residual matrices and means. The genetic
  covariances between groups are estimated too.

- repeated:

  If `TRUE`, add a permanent-environment effect (`permanent`) for
  individuals with several records, and report repeatabilities.

- maternal:

  If `TRUE`, add a maternal genetic effect (`maternal`) linked through
  the dams in `pedigree`. The direct-maternal covariance is fixed at
  zero. Unknown dams become unrelated founders, one per individual.

- age:

  Numeric column (age, days in milk) for a random regression model:
  genetic and, with `repeated = TRUE`, permanent-environment values
  follow Legendre polynomials in `age` (Kirkpatrick et al. 1990). Not
  yet available with `by` or `traits`.

- age_order:

  Degree of the polynomial: 1 (lines), 2 or 3 (curves), or 0 (no change
  with age). Give two values, such as `c(2, 1)`, for different genetic
  and permanent-environment degrees.

- age_breaks:

  Break points splitting `age` into classes with their own residual
  matrices, such as `c(1, 3, 5)`. Default: one residual matrix.

- age_bin:

  Bin width for `age`, such as 1, 5 or 10. Ages are rounded to the
  nearest multiple of `age_bin` before fitting. Default: exact ages.

- age_mean_order:

  Degree of the fixed mean curve in `age`. Default: the largest of
  `age_order`, and at least 1.

- basis:

  ilr basis from
  [`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html)
  or
  [`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html),
  matched to `parts` by row name (row names that do not match the parts
  are an error; a basis without row names is used in the order of
  `parts`). Default: the pivot basis. Only the coordinate summaries
  depend on it.

- traits:

  Numeric columns of `data` holding other traits to fit jointly with the
  composition. Missing values are allowed. Gaussian traits are centred
  and rescaled before fitting (kept in `fit$trait_scaling`); summaries
  do not depend on this.

- trait_family:

  Family of each trait in `traits`: `"gaussian"`, `"poisson"` or
  `"threshold"` (probit). One value, or one per trait. Non-Gaussian
  traits are summarised on the latent scale. Threshold traits have their
  residual variance fixed at 1 and are placed last.

- drop_incomplete:

  If `TRUE`, drop records with missing values or ids not in the
  pedigree; if `FALSE`, stop.

- scale_covariates:

  If `TRUE`, numeric covariates are centred and scaled before fitting
  (kept in `fit$covariate_scaling`). Use it for covariates such as birth
  year that make the equations singular. The summaries do not change.

- by_genetic:

  With `by`: `"full"`, one unstructured matrix over trait x group, or
  `"shared"`, group genetic matrices `G0 + G_g` with cross-group
  covariance `G0`, which keeps cross-group correlations between 0 and 1.

- random_structure:

  Structure of the extra random effects and the permanent environment:
  `"us"`, a full matrix, or `"idv"`, one variance shared by all
  coordinates. `"idv"` is basis-free and cannot be used with `traits`.

- threshold_prior:

  `"probit"` gives threshold-trait means a normal prior with variance 1
  plus the number of variance components, and keeps `alpha.V = 1` for
  their rows. `"same"` uses the prior of the other responses and flat
  fixed-effect priors.

- prune:

  If `TRUE`, drop pedigree members that carry no information
  ([`MCMCglmm::prunePed()`](https://rdrr.io/pkg/MCMCglmm/man/prunePed.html)).
  Results are unchanged.

- relmat:

  Instead of a pedigree: either a relationship matrix among individuals,
  such as a genomic relationship matrix (GRM), with the ids as row and
  column names; or a phylogeny (an `ape` `"phylo"` tree whose tip labels
  are the ids) for a phylogenetic model across species. A matrix must be
  positive definite; a GRM often needs a small value added to its
  diagonal first. A tree is scaled to a root-to-tip height of 1, so with
  a phylogeny `h2_*` is phylogenetic heritability, the share of variance
  that follows the phylogeny (Lynch 1991; Pagel's lambda). `maternal`
  and `prune` need a pedigree.

- prior:

  Prior on the covariance matrices, all with an isotropic scale of half
  the mean ilr variance: `"px"`, parameter expanded with `alpha.V = 1`
  and `nu = d + 1`; `"iw"`, inverse-Wishart with `nu = d`; `"px_wide"`,
  parameter expanded with `alpha.V = 1000` and `nu = d`. Check it with
  [`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md).

- nitt, burnin, thin:

  MCMC iterations, burn-in and thinning interval.

- progress:

  Show a progress bar? Runs the chain in a background process and needs
  'callr' and 'cli'. Results are the same. Off by default while knitr
  runs, so the bar stays out of knitted documents.

- verbose:

  Print MCMCglmm's iteration counter? Ignored with `progress = TRUE`.

- ...:

  Passed to
  [`MCMCglmm::MCMCglmm()`](https://rdrr.io/pkg/MCMCglmm/man/MCMCglmm.html).

## Value

An object of class `comp_animal`: a list with the MCMCglmm fit
(`model`), the `basis`, `parts`, the variance `components` and their
`dims` in MCMCglmm's order, the `prior`, the `inputs` used to refit, and
the `call`.

## Details

The basic model is `cbind(z1, ..., z_{D-1}) ~ trait - 1`, with
`random = ~ us(trait):animal` and `rcov = ~ us(trait):units`. Each
option below adds terms;
[`vignette("model-extensions")`](https://alexisgarretson.com/compQG/articles/model-extensions.md),
[`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md)
and
[`vignette("outside-traits")`](https://alexisgarretson.com/compQG/articles/outside-traits.md)
show the terms and when to use them.

The default chain is for a first look only. See
[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md)
for chain lengths and the priors.

## References

Hadfield JD (2010). MCMC methods for multi-response generalized linear
mixed models: the MCMCglmm R package. Journal of Statistical Software
33(2):1-22.
[doi:10.18637/jss.v033.i02](https://doi.org/10.18637/jss.v033.i02)

Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
selection and evolution of growth trajectories. Genetics 124:979-993.
[doi:10.1093/genetics/124.4.979](https://doi.org/10.1093/genetics/124.4.979)

## See also

[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) for
the results,
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
and
[`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md)
for convergence,
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
for the prior.

## Examples

``` r
# A tiny chain, so the example runs in about a second.
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
                       pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
fit
#> Compositional animal model (ilr scale, MCMCglmm)
#>   Parts (4): p1, p2, p3, p4
#>   Records: 300 on 300 individuals
#>   Variance components: animal, units
#>   Posterior draws kept: 200
compQG(fit, prop_method = "delta")
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#> 
#> Range of h2 over all log-contrasts
#>  parameter estimate    lower upper  ess
#>     h2_min    0.113 4.73e-05 0.261 27.8
#>     h2_max    0.521 3.31e-01 0.689 74.6
#> 
#> Leading genetic axis: share of genetic variance, clr loadings
#>   parameter estimate  lower  upper   ess
#>  gmax_share   0.5572  0.444 0.7543  48.4
#>    gmax[p1]   0.0127 -0.743 0.8538  76.6
#>    gmax[p2]  -0.5600 -0.865 0.0862 114.7
#>    gmax[p3]  -0.0252 -0.842 0.6215  72.9
#>    gmax[p4]   0.5945 -0.149 0.8660  39.0
#> 
#> Heritability of log-ratios
#>           parameter estimate    lower upper  ess
#>  h2_logratio[p1/p2]    0.430 2.21e-01 0.619 45.4
#>  h2_logratio[p1/p3]    0.286 1.43e-01 0.498 31.8
#>  h2_logratio[p1/p4]    0.303 1.25e-01 0.500 31.9
#>  h2_logratio[p2/p3]    0.260 7.81e-02 0.481 31.6
#>  h2_logratio[p2/p4]    0.356 1.35e-01 0.573 51.7
#>  h2_logratio[p3/p4]    0.188 4.88e-05 0.395 47.8
#> 
#> Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions
#>           parameter estimate    lower  upper  ess
#>  VA_logratio[p1/p2]    0.324 1.49e-01  0.534 55.0
#>  VA_logratio[p1/p3]    0.275 1.11e-01  0.507 31.7
#>  VA_logratio[p1/p4]    0.313 8.53e-02  0.533 35.6
#>  VA_logratio[p2/p3]    0.254 8.79e-02  0.546 42.4
#>  VA_logratio[p2/p4]    0.417 1.31e-01  0.746 37.7
#>  VA_logratio[p3/p4]    0.249 6.93e-05  0.581 57.4
#>        CVA_prop[p1]   26.322 1.99e+01 36.249 69.7
#>        CVA_prop[p2]   34.547 2.43e+01 45.717 66.7
#>        CVA_prop[p3]   32.576 2.03e+01 48.692 20.2
#>        CVA_prop[p4]   46.892 2.52e+01 64.194 25.1
#> 
#> Heritability of proportions
#>    parameter estimate  lower upper  ess
#>  h2_prop[p1]    0.411 0.2060 0.569 59.7
#>  h2_prop[p2]    0.398 0.2180 0.629 47.4
#>  h2_prop[p3]    0.219 0.0823 0.441 20.7
#>  h2_prop[p4]    0.281 0.0776 0.448 27.6
#> 
#> Genetic correlations of proportions (shaped by the unit sum)
#>       parameter estimate  lower  upper  ess
#>  rG_prop[p1/p2]   -0.766 -0.934 -0.556 41.7
#>  rG_prop[p1/p3]   -0.534 -0.794 -0.125 67.6
#>  rG_prop[p1/p4]   -0.119 -0.595  0.350 61.9
#>  rG_prop[p2/p3]   -0.128 -0.573  0.432 57.9
#>  rG_prop[p2/p4]   -0.227 -0.719  0.145 61.5
#>  rG_prop[p3/p4]    0.317 -0.347  1.000 49.4
#> 
#> Some effective sample sizes are below 400.
```
