# Troubleshooting

This page collects the messages `compQG` gives, what causes them and
what to do. Most checks run before any MCMC, so problems show up in
seconds. Each example below triggers the message on a small simulated
data set.

``` r

library(compQG)
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.15,
                                        d = 0.05)))
parts <- c("a", "b", "c", "d")
quick <- function(...) fit_comp_animal(..., nitt = 200, burnin = 100,
                                       thin = 1)
```

## Data

### Zeros in the parts

``` r

dz <- dat
dz$d[1:5] <- 0
quick(dz, parts, ped)
#> Error: `data[parts]` contains 5 zero(s): d (5). Replace them, for example with
#>   data[parts] <- comp_replace_zeros(data[parts], delta = 1e-3)
```

A zero has no log-ratio. Replace zeros with
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html),
as the message suggests, and check that results hold for other values of
`delta` or with `method = "squeeze"`. With counts, a `delta` near 0.65
divided by a typical row total is a sensible default; much smaller
values lower heritability estimates. If one part is zero in many
records, consider merging it with a related part. See
[`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html),
section 7.

Estimated proportions, such as cell-type fractions from deconvolution,
often have no exact zeros but many values near 1e-6. No error is raised,
yet those values give extreme log-ratios that can drive the fit. Setting
`below_delta = TRUE` in
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html)
treats every value below `delta` as a zero; compare the results with and
without it.

### Rows that do not sum to 1

``` r

dr <- dat
dr[parts] <- dr[parts] * runif(nrow(dr), 0.8, 1.2)
fit <- quick(dr, parts, ped)
#> Warning: Rows of `data[parts]` rescaled to sum to 1 (row sums range from 0.8005
#> to 1.2).
```

Each row is rescaled to sum to 1, which is right for counts and for
proportions with rounding error. A wide range of row sums can also mean
that a part is missing from `parts`, which changes every log-ratio. Rows
that all sum to exactly 100 are read as percentages, with a message
instead of a warning.

### Missing values and ids not in the pedigree

``` r

dm <- dat
dm$a[1:3] <- NA
dm$animal[4] <- "not_in_pedigree"
quick(dm, parts, ped)
#> Error: 4 of 300 records cannot be used: 3 with missing values in `parts`; 1 with id not in `pedigree`.
#> Set `drop_incomplete = TRUE` to drop them.
```

By default nothing is dropped silently. `drop_incomplete = TRUE` drops
those records and reports how many. Missing values in outside traits
(`traits =`) are allowed; MCMCglmm imputes them.

### The id column has another name

``` r

di <- dat
names(di)[1] <- "bird"
quick(di, parts, ped)
#> Error: `data` has no id column `animal`; set `id`.
```

Name it: `fit_comp_animal(..., id = "bird")`.

## Pedigree

The pedigree may have its columns in any order if the parents are called
`dam` and `sire`; otherwise the first three columns are taken as id,
dam, sire. Unknown parents may be `NA`, `0` or `""`. Parents not listed
as individuals are added as founders, and the pedigree is sorted so
parents come before offspring. Some problems cannot be fixed
automatically:

``` r

pb <- ped
pb$sire[pb$animal == "g1_1"] <- pb$dam[pb$animal == "g1_2"]
quick(dat, parts, pb)
#> Error: `pedigree` lists individuals as both a dam and a sire: g0_48
```

An individual listed as both a dam and a sire is usually a coding error.

``` r

ps <- ped
ps$dam[ps$animal == "g1_3"] <- "g1_3"
quick(dat, parts, ps)
#> Error: `pedigree` lists some individuals as their own parent: g1_3.
```

## Model set-up

### Covariates with a large mean

``` r

dat$year <- sample(2010:2012, nrow(dat), replace = TRUE)
fit <- quick(dat, parts, ped, covariates = "year")
#> Warning: Covariate(s) `year` have a large mean for their spread; consider
#> `scale_covariates = TRUE`.
```

A covariate such as birth year, with a large mean and a small spread, is
nearly collinear with the intercept. On large data sets this makes
MCMCglmm stop with “Mixed model equations singular”. Use
`scale_covariates = TRUE`; only the units of the slopes change.

The same error can also come from a covariate that is constant, or
confounded with another one (two covariates that are the same up to a
constant, or a factor level that occurs only with one level of another
factor).
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
catches the obvious cases before fitting.

### Unsupported combinations

``` r

dl <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.15,
                                       d = 0.05)),
                    n_records = 2, ages = c(1, 2))
dl$sex <- sample(c("F", "M"), nrow(dl), replace = TRUE)
quick(dl, parts, ped, age = "age", by = "sex", repeated = TRUE)
#> Error: Random regression (`age`) cannot yet be combined with `by` or `traits`.
```

Random regression does not yet combine with `by` or `traits`.

``` r

quick(dl, parts, ped, age = "age", repeated = TRUE, age_breaks = c(5, 10))
#> Error: No records in age class(es) 5-10, >=10; change `age_breaks`.
```

Every `age_breaks` class needs records.

``` r

quick(dat, parts, ped, covariates = "offset(year)")
#> Error: Offsets are not supported (MCMCglmm ignores them).
```

MCMCglmm ignores [`offset()`](https://rdrr.io/r/stats/offset.html) terms
without saying so, so `compQG` refuses them. Offsets for sequencing
depth or total counts are not needed, since log-ratios do not depend on
the row total.

## Fitting and convergence

### Low effective sample sizes

[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
notes when some effective sample sizes are below 400, and
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
flags low ESS, high autocorrelation and Heidelberger-Welch failures.
Increase `nitt` and `thin` together; see
[`vignette("priors-convergence")`](https://alexisgarretson.com/compQG/articles/priors-convergence.md).
A variance component that drifts for the whole chain often belongs to a
random effect with very few levels, or one confounded with a fixed
effect. For nuisance effects, `random_structure = "idv"` fits one
variance instead of a matrix and mixes better.

### R-hat above 1.1 in comp_gelman()

The chains disagree. Run longer. If one chain is stuck, its trace
(`plot(g$pooled, type = "trace")`) shows a region the others never
visit, which points to a weakly identified component.

### Results that move between priors

The data say little about that summary. Report it with its prior from
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md),
or collect data that inform it: relatives of opposite sex for cross-sex
correlations, dams with several offspring for maternal effects.

### Slow fits

Run time grows with the number of records, the pedigree size and the
cube of the number of responses (D - 1 coordinates plus outside traits).
`prune = TRUE` drops uninformative pedigree members, and merging rare
parts reduces D. `comp_gelman(cores = )` runs chains in parallel.

### Slow compQG()

The exact proportion-scale summaries run Monte Carlo integration for
every posterior draw. Use `n_draws = 500` or `prop_method = "delta"` for
quick looks and `cores =` to spread the work. Keep the exact method for
final results.

## Results

### h2_prop and h2_logratio disagree

They describe different traits. Rare parts have little room to vary on
the proportion scale; see
[`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md),
section 3.

### Strongly negative rG_prop

Part of every proportion-scale correlation is forced by the unit sum,
most strongly between the largest parts. `rG_logratio` (with
`logratios =`) and balances (`coords = TRUE`) are free of it.

### Coordinate heritabilities in summary(fit)

They depend on the basis, so nothing in
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
matches them unless you ask for `coords = TRUE`. See
[`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md).

### Numbers differ slightly between runs

The proportion-scale rows use Monte Carlo draws. Pass the printed seed
as `seed =` to reproduce them.

## Getting help

When you report a problem, include the output of
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html), the call to
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md),
the full message, and if possible a small simulated data set that
reproduces it
([`simulate_pedigree()`](https://alexisgarretson.com/compQG/reference/simulate_pedigree.md)
and
[`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md)
make one quickly). Issues go to
<https://github.com/alexis-catherine/compQG/issues>.
