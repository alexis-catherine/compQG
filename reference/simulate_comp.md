# Simulate compositional phenotypes on a pedigree

Draws breeding values and residuals on the ilr scale from `params`, maps
them to proportions, and optionally adds multinomial count sampling
(with zeros replaced by
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html)).

## Usage

``` r
simulate_comp(
  pedigree,
  params = comp_params(),
  counts = NULL,
  delta = 0.001,
  phenotyped = NULL,
  VM = NULL,
  n_records = 1,
  VPE = NULL,
  ages = NULL,
  VA_slope = NULL,
  groups = NULL,
  rG_groups = 1
)
```

## Arguments

- pedigree:

  Pedigree with columns id, dam, sire (in that order), parents before
  offspring, e.g. from
  [`simulate_pedigree()`](https://alexisgarretson.com/compQG/reference/simulate_pedigree.md).

- params:

  Output of
  [`comp_params()`](https://alexisgarretson.com/compQG/reference/comp_params.md).
  With `groups`, ignored.

- counts:

  If `NULL`, proportions are observed without error. Otherwise, the mean
  sequencing or counting depth; each record's depth varies lognormally
  around it.

- delta:

  Zero replacement value, used only with `counts`.

- phenotyped:

  Optional ids of the individuals to return. Default: everyone in the
  pedigree.

- VM:

  Optional maternal genetic covariance matrix on the ilr scale, the same
  size as `params$VA`. Each record then also carries its dam's maternal
  genetic value, as fitted by `fit_comp_animal(maternal = TRUE)`.

- n_records:

  Number of records per individual.

- VPE:

  With `n_records > 1`, an optional permanent-environment covariance
  matrix on the ilr scale, shared by all records of an individual.
  `params$VR` is then the variance between records of the same
  individual.

- ages:

  Optional ages of the records, one per record (length `n_records`);
  returned in an `age` column. With `VA_slope`, the genetic values
  change linearly with age.

- VA_slope:

  With `ages`, the covariance matrix (ilr scale) of the genetic slopes
  on age. Genetic values follow `a0 + phi1(t) a1`, where `phi1` is the
  normalised first-degree Legendre polynomial of age over the range of
  `ages` (as `fit_comp_animal(age = )` uses), `a0` has covariance
  `params$VA` and `a1` covariance `VA_slope`, independent of `a0`.
  `params$VA` is then the genetic variance at the middle of the age
  range.

- groups:

  Optional named list of
  [`comp_params()`](https://alexisgarretson.com/compQG/reference/comp_params.md)
  objects, one per group (such as `list(F = pF, M = pM)`), with the same
  parts and basis. Each individual is assigned a group at random,
  returned in a `group` column, and gets that group's mean, genetic and
  residual matrices.

- rG_groups:

  With `groups`, the genetic correlation between groups: the genetic
  values of groups `i` and `j` have covariance `rG_groups * S_i S_j'`,
  where `S` is the symmetric square root of each group's `VA`. With
  equal matrices, every log-ratio then has cross-group genetic
  correlation `rG_groups`.

## Value

A data frame with an `animal` column (plus `record`, `age` or `group`
columns where used) and one column of proportions per part. The true
breeding values (ilr scale) and `params` are attached as attributes
`"breeding_values"` and `"params"`.

## Details

Besides the basic design (one record per individual), this can simulate
the designs that
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
fits, with known answers for recovery and power studies:

- repeated records (`n_records`), with a permanent-environment effect
  (`VPE`), for `fit_comp_animal(repeated = TRUE)`;

- random regression on age (`ages`, `VA_slope`), for
  `fit_comp_animal(age = "age", age_order = 1, repeated = TRUE)`;

- groups such as the sexes (`groups`, `rG_groups`), for
  `fit_comp_animal(by = "group")`;

- maternal genetic effects (`VM`), for
  `fit_comp_animal(maternal = TRUE)`.

The true values of the summaries that
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports for these designs, named as it names them, are attached as
`attr(x, "truth")` where they are simple to state: per-age `VA_logratio`
and `h2_logratio` for random regression, and the cross-group genetic
correlation of each log-ratio for groups.

## See also

[`vignette("repeated-measures")`](https://alexisgarretson.com/compQG/articles/repeated-measures.md)
and
[`vignette("model-extensions")`](https://alexisgarretson.com/compQG/articles/model-extensions.md)
for simulated designs.

Other simulation:
[`comp_params()`](https://alexisgarretson.com/compQG/reference/comp_params.md),
[`simulate_pedigree()`](https://alexisgarretson.com/compQG/reference/simulate_pedigree.md),
[`simulate_trait()`](https://alexisgarretson.com/compQG/reference/simulate_trait.md)

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_comp(ped, comp_params())
head(dat)
#>   animal        p1        p2         p3         p4
#> 1   g0_1 0.2189011 0.5536118 0.21670828 0.01077886
#> 2   g0_2 0.2510315 0.5103976 0.09991877 0.13865218
#> 3   g0_3 0.3206660 0.4425893 0.14536735 0.09137730
#> 4   g0_4 0.2802861 0.5030019 0.19987298 0.01683908
#> 5   g0_5 0.3643113 0.2673899 0.30191895 0.06637980
#> 6   g0_6 0.5625549 0.1206536 0.25141051 0.06538095
summary(rowSums(dat[-1]))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>       1       1       1       1       1       1 

# Three records per individual at ages 1, 2 and 3, with genetic slopes
tp <- comp_params()
long <- simulate_comp(ped, tp, n_records = 3, VPE = 0.2 * tp$VR,
                      ages = 1:3, VA_slope = 0.5 * tp$VA)
head(long)
#>   animal record age        p1         p2         p3         p4
#> 1   g0_1      1   1 0.3600988 0.49533788 0.10549318 0.03907011
#> 2   g0_2      1   1 0.1528291 0.56558417 0.13606633 0.14552043
#> 3   g0_3      1   1 0.3341925 0.38360331 0.15551038 0.12669380
#> 4   g0_4      1   1 0.4986134 0.39714518 0.09150224 0.01273919
#> 5   g0_5      1   1 0.6670754 0.05486177 0.05218772 0.22587507
#> 6   g0_6      1   1 0.5546009 0.13035263 0.21823140 0.09681505
head(attr(long, "truth"))
#> age=1:VA_logratio[p1/p2] age=1:VA_logratio[p1/p3] age=1:VA_logratio[p1/p4] 
#>                0.4520833                0.4520833                0.3937500 
#> age=1:VA_logratio[p2/p3] age=1:VA_logratio[p2/p4] age=1:VA_logratio[p3/p4] 
#>                0.5104167                0.4520833                0.4520833 
```
