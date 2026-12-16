# Model extensions

The basic `compQG` model has an additive genetic and a residual
covariance matrix for the ilr coordinates and one mean per coordinate.
This article adds, one at a time:

1.  covariates (fixed effects);
2.  extra random effects such as batch, cage or litter;
3.  separate genetics for each sex (`by`);
4.  maternal genetic effects (`maternal = TRUE`);
5.  large pedigrees and messy data;
6.  a genomic relationship matrix or a phylogeny instead of a pedigree
    (`relmat`).

Repeated records and random regression on age have their own article,
[`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md),
and outside traits are in
[`vignette("outside-traits")`](https://alexisgarretson.com/compQG/articles/outside-traits.md).

``` r

library(compQG)
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
tp <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                  h2 = 0.3, structure = "pleio")
parts <- c("neut", "lymph", "mono", "eos")
```

Each section prints the model term it adds, so you can relate it to
MCMCglmm. Where `D` parts give `k = D - 1` ilr coordinates, `trait` in
these formulas indexes the coordinates.

## 1. Covariates

    fixed = cbind(z1, ..., zk) ~ trait - 1 + trait:age + trait:sex

Each covariate gets its own coefficient for each coordinate, so its
effect on the composition is unrestricted. Numeric and factor covariates
are both accepted.

``` r

dat <- simulate_comp(ped, tp)
dat$age <- round(runif(nrow(dat), 1, 8), 1)
dat$birth_year <- sample(2010:2015, nrow(dat), replace = TRUE)
fit_cov <- fit_comp_animal(dat, parts, ped,
                           covariates = c("age", "birth_year"),
                           scale_covariates = TRUE,
                           nitt = 23000, burnin = 3000, thin = 20)
fit_cov$covariate_scaling
#> $age
#>   centre    scale
#> 4.443500 2.046069
#>
#> $birth_year
#>      centre       scale
#> 2012.545625    1.726204
```

A covariate with a large mean and a small spread, such as birth year, is
nearly collinear with the intercept and can make MCMCglmm’s mixed-model
equations singular.
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
warns when \|mean\| / sd exceeds 100. `scale_covariates = TRUE` centres
and scales numeric covariates; only the units of the slopes in
`fit$model$Sol` change, and
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
reports them in original units.

Heritabilities are conditional on the covariates by default, and
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
adds `R2_fixed_logratio[a/b]`, the share of each log-ratio’s variance
they explain
([`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md),
section 5). Proportion-scale summaries average over the records’
fixed-effect predictions. Offsets are refused, because MCMCglmm drops
[`offset()`](https://rdrr.io/r/stats/offset.html) terms without a
message.

## 2. Extra random effects

    random = ~ us(trait):animal + us(trait):batch

List grouping factors in `random`. Each gets its own covariance matrix,
and [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports its share of each log-ratio’s variance as
`prop_<effect>_logratio[a/b]`, counted in the phenotypic variance. These
effects are not linked to the pedigree.

``` r

dat$batch <- factor(sample(paste0("b", 1:30), nrow(dat), replace = TRUE))
fit_rand <- fit_comp_animal(dat, parts, ped, random = "batch",
                            random_structure = "idv",
                            nitt = 23000, burnin = 3000, thin = 20)
s_rand <- compQG(fit_rand, seed = 1)
s_rand[grepl("^prop_batch", s_rand$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Variance shares of other random effects
#>                        parameter estimate    lower   upper  ess
#>  prop_batch_logratio[neut/lymph] 0.000862 3.23e-09 0.00499 1000
#>   prop_batch_logratio[neut/mono] 0.001058 4.14e-09 0.00600 1000
#>    prop_batch_logratio[neut/eos] 0.000656 2.67e-09 0.00380 1000
#>  prop_batch_logratio[lymph/mono] 0.000585 2.26e-09 0.00340 1000
#>   prop_batch_logratio[lymph/eos] 0.000709 2.70e-09 0.00421 1000
#>    prop_batch_logratio[mono/eos] 0.000491 2.03e-09 0.00283 1000
#>
#> Monte Carlo seed: 1
```

There is no batch effect in these data, and the shares are close to
zero.

The default `random_structure = "us"` estimates a full covariance matrix
for each effect: k(k + 1) / 2 parameters, which is a lot for a factor
with 30 levels. `"idv"` gives each effect one variance shared by every
coordinate (V = sigma^2 I). Because every ilr basis is a rotation of the
others, sigma^2 I means the same thing in any basis, so `"idv"` keeps
the results basis-free. It assumes the effect adds the same variance to
every balance, which suits nuisance effects. Keep `"us"` for effects
whose share of each log-ratio you want to compare. `"idv"` cannot be
combined with `traits`, whose scale differs from the coordinates’.

(A diagonal `idh()` structure is not offered: independent variances per
coordinate depend on the basis.)

## 3. Separate genetics for each sex: `by`

    random = ~ us(trait:sex):animal
    rcov   = ~ us(at.level(sex, "F"):trait):units + us(at.level(sex, "M"):trait):units

With `by = "sex"`, each sex gets its own genetic matrix, residual matrix
and means. The genetic matrix is estimated jointly over both sexes, so
it also holds the cross-sex genetic covariances, estimable from
relatives of opposite sex. Here `simulate_comp(groups = )` gives females
and males the same parameters but a cross-sex genetic correlation of
0.7:

``` r

dat_sex <- simulate_comp(ped, groups = list(F = tp, M = tp), rG_groups = 0.7)
table(dat_sex$group)
#>
#>   F   M
#> 805 795
attr(dat_sex, "truth")[1:3]
#> rG_F_M[neut/lymph]  rG_F_M[neut/mono]   rG_F_M[neut/eos]
#>                0.7                0.7                0.7
```

``` r

fit_sex <- fit_comp_animal(dat_sex, parts, ped, by = "group",
                           nitt = 23000, burnin = 3000, thin = 20)
s_sex <- compQG(fit_sex, seed = 1, prop_method = "delta")
s_sex[grepl("\\[neut/lymph\\]", s_sex$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Heritability of log-ratios
#>                  parameter estimate lower upper ess
#>  F:h2_logratio[neut/lymph]    0.449 0.329 0.576 454
#>  M:h2_logratio[neut/lymph]    0.464 0.341 0.610 520
#>
#> Genetic correlations of proportions (shaped by the unit sum)
#>              parameter estimate  lower  upper   ess
#>  F:rG_prop[neut/lymph]   -0.914 -0.964 -0.851  81.6
#>  M:rG_prop[neut/lymph]   -0.939 -0.973 -0.891 162.9
#>
#> Genetic correlations between groups or ages
#>           parameter estimate lower upper ess
#>  rG_F_M[neut/lymph]    0.784 0.631 0.912 108
#>
#> Some effective sample sizes are below 400.
```

Every summary is reported per sex, prefixed `F:` and `M:`, and
`rG_F_M[a/b]` is the genetic correlation of log(a / b) between the
sexes. A value near 1 means the log-ratio is genetically the same trait
in both sexes; well below 1 means sex-specific genetic variation, which
allows sexual dimorphism to evolve.

``` r

plot(s_sex, sections = c("logratio", "cross"))
```

![plot of chunk by-plot](figures/model-extensions-by-plot-1.png)

These models need a lot of data: each sex has its own k x k genetic
matrix plus a k x k cross-sex block. With `by_genetic = "shared"`, each
sex’s genetic values are a shared part plus a sex-specific deviation, so
the genetic matrix of sex g is G0 + G_g and the cross-sex covariance is
G0:

    random = ~ us(trait):animal + us(at.level(sex, "F"):trait):animal
                                + us(at.level(sex, "M"):trait):animal

This assumes cross-sex genetic correlations between 0 and 1, which suits
most traits, and has fewer free parameters per matrix. In a small
simulation (4 replicates, 600 animals per sex, true cross-sex
correlation 0.66), `"full"` estimated 0.43 and `"shared"` 0.52 on
average. Both pull the cross-sex correlation toward zero at this sample
size. Keep the default `"full"` in general, and try `"shared"` when the
cross-sex correlation is the main question and you expect it to be
positive.

Extra random effects stay shared across groups. `by` cannot yet be
combined with `age`.

## 4. Maternal genetic effects

    random = ~ us(trait):animal + us(trait):maternal   # both linked by the pedigree

With `maternal = TRUE`, each record also gets the genetic value of its
dam for maternal performance, with covariances between relatives from
the pedigree, as in the direct effect. The dams come from `pedigree`. An
individual whose dam is unknown gets an unrelated dam of its own, shared
by all of its records.

`simulate_comp(VM = )` adds a maternal genetic effect. Here it is 60% of
the direct genetic variance:

``` r

dat_m <- simulate_comp(ped, tp, VM = 0.6 * tp$VA)
```

``` r

fit_m <- fit_comp_animal(dat_m, parts, ped, maternal = TRUE,
                         nitt = 23000, burnin = 3000, thin = 20)
fit_nom <- fit_comp_animal(dat_m, parts, ped,
                           nitt = 23000, burnin = 3000, thin = 20)
s_m <- compQG(fit_m, seed = 1, prop_method = "delta")
s_nom <- compQG(fit_nom, seed = 1, prop_method = "delta")
s_m[grepl("\\[neut/lymph\\]", s_m$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Heritability of log-ratios
#>                parameter estimate lower upper ess
#>  h2_logratio[neut/lymph]    0.352 0.227  0.47 416
#>
#> Total heritability of log-ratios, (V_A + V_M / 2) / V_P
#>                      parameter estimate lower upper ess
#>  h2_total_logratio[neut/lymph]    0.481 0.383 0.592 346
#>
#> Variance shares of other random effects
#>                           parameter estimate lower upper ess
#>  prop_maternal_logratio[neut/lymph]    0.258 0.187 0.326 413
#>
#> Genetic correlations of proportions (shaped by the unit sum)
#>            parameter estimate  lower upper  ess
#>  rG_prop[neut/lymph]    -0.95 -0.988  -0.9 75.6
#>
#> Some effective sample sizes are below 400.
```

The rows are:

- `h2_logratio[a/b]`: direct heritability, V_A / V_P;
- `prop_maternal_logratio[a/b]`: maternal genetic share, V_M / V_P (m²);
- `h2_total_logratio[a/b]`: total heritability, (V_A + 0.5 V_M) / V_P
  (Willham 1972), the heritability that governs the response to
  selection when both effects are present.

The phenotypic variance V_P includes V_M. Leaving a real maternal effect
out of the model pushes it into the direct heritability:

``` r

lr <- "h2_logratio[neut/lymph]"
c(with_maternal = s_m$estimate[s_m$parameter == lr],
  without_maternal = s_nom$estimate[s_nom$parameter == lr])
#>    with_maternal without_maternal
#>        0.3524211        0.4858581
```

The direct-maternal genetic covariance is fixed at zero, because
MCMCglmm cannot estimate it across several responses. Where it is
negative, as it often is, h2 and m² are both biased. One log-ratio can
be checked on its own with a univariate MCMCglmm model,
`random = ~ str(animal + maternal)`. To separate maternal genetic from
maternal environmental effects, also put a column of dam ids in
`random`. Maternal variances are often weakly informed; check them with
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md).

## 5. Large pedigrees and messy data

- `prune = TRUE` drops pedigree members who are not ancestors of a
  recorded individual. They carry no information, and leaving them out
  speeds up each iteration. Results are the same.
- `drop_incomplete = TRUE` drops records with missing parts, covariates
  or ids, or ids that are not in the pedigree, and reports how many. By
  default the fit stops with a count of each, so nothing is dropped
  silently.
- `id = "cow_id"` names the id column when it is not called `animal`.

See
[`vignette("troubleshooting")`](https://alexisgarretson.com/compQG/articles/troubleshooting.md)
for the messages these checks give.

## 6. Genomic or phylogenetic relatedness: `relmat`

Instead of a pedigree, give `relmat`: either a relationship matrix among
individuals, such as a genomic relationship matrix (GRM), or a
phylogeny.

``` r

# GRM with the ids as row and column names
fit_g <- fit_comp_animal(dat, parts, relmat = grm + diag(0.01, nrow(grm)))

# Phylogeny ("phylo" object from ape); tip labels are species ids
fit_p <- fit_comp_animal(dat_species, parts, relmat = tree)
```

A matrix must be positive definite; a GRM usually needs a small value
added to its diagonal. A tree is scaled to a root-to-tip height of 1, so
in a phylogenetic model `h2_*` is phylogenetic heritability: the share
of variance among species that follows the phylogeny (Lynch 1991;
Pagel’s lambda). With several records per species, use `repeated = TRUE`
to separate species effects that do not follow the tree. `maternal` and
`prune` need a pedigree.

## Combining extensions

Most extensions combine freely: covariates, random effects, `maternal`,
`repeated` and `traits` can all be used together. The exceptions are:

| Combination                              | Status                        |
|------------------------------------------|-------------------------------|
| `by` with `age`                          | not yet available             |
| `age` with `traits`                      | not yet available             |
| `random_structure = "idv"` with `traits` | not available (scales differ) |
| `relmat` with `maternal` or `prune`      | needs a pedigree              |

## References

- Lynch M (1991). Methods for the analysis of comparative data in
  evolutionary biology. *Evolution* 45:1065-1080.
- Willham RL (1972). The role of maternal effects in animal
  breeding: III. Biometrical aspects of maternal effects in animals.
  *Journal of Animal Science* 35:1288-1293.
  [doi:10.2527/jas1972.3561288x](https://doi.org/10.2527/jas1972.3561288x)
- Wilson AJ, Réale D, Clements MN, et al. (2010). An ecologist’s guide
  to the animal model. *Journal of Animal Ecology* 79:13-26.
  [doi:10.1111/j.1365-2656.2009.01639.x](https://doi.org/10.1111/j.1365-2656.2009.01639.x)
