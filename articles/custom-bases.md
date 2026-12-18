# Custom bases

You never *need* to choose an ilr basis: every summary
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports by default is the same whatever basis the model was fitted in
(see
[`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html),
section 5). Sometimes the coordinates themselves are of interest, for
example the heritability of the balance between myeloid and lymphoid
cells. That needs a basis in which one coordinate is that balance.

This article shows how to build such a basis from a sequential binary
partition, fit the model in it, and read the coordinate-level results.
It also covers bases from other packages, rotations, and the lighter
alternative of naming log-ratios without changing the basis.

``` r

library(compQG)
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
truth <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                     h2 = 0.3, structure = "pleio")
dat <- simulate_comp(ped, truth)
parts <- c("neut", "lymph", "mono", "eos")
```

## 1. Balances and sequential binary partitions

A balance contrasts one group of parts with another:

b = \sqrt{\frac{r s}{r + s}} \\ \log \frac{g(\text{first
group})}{g(\text{second group})},

where g() is the geometric mean and r and s are the group sizes. The
scaling factor makes the balances orthonormal, so a set of them forms a
valid ilr basis.

A sequential binary partition (SBP) builds D - 1 balances by splitting
the parts in two, then splitting each group again, until every part
stands alone. For white blood cells, lineage gives a natural partition:

1.  myeloid cells (neutrophils, monocytes, eosinophils) against lymphoid
    cells (lymphocytes);
2.  within myeloid: neutrophils against monocytes and eosinophils;
3.  monocytes against eosinophils.

Write it as a matrix with one row per part and one column per split: `1`
for parts in the first group, `-1` for the second, `0` for parts not in
that split.

``` r

partition <- cbind(
  myeloid_vs_lymphoid = c(neut = 1, lymph = -1, mono = 1, eos = 1),
  neut_vs_mono_eos    = c(1, 0, -1, -1),
  mono_vs_eos         = c(0, 0, 1, -1))
rownames(partition) <- parts
partition
#>       myeloid_vs_lymphoid neut_vs_mono_eos mono_vs_eos
#> neut                    1                1           0
#> lymph                  -1                0           0
#> mono                    1               -1           1
#> eos                     1               -1          -1

Psi_sbp <- comp_sbp_basis(partition)
round(Psi_sbp, 3)
#>           z1     z2     z3
#> neut   0.289  0.816  0.000
#> lymph -0.866  0.000  0.000
#> mono   0.289 -0.408  0.707
#> eos    0.289 -0.408 -0.707
#> attr(,"contrasts")
#> [1] "neut+mono+eos / lymph" "neut / mono+eos"       "mono / eos"
attr(Psi_sbp, "contrasts")
#> [1] "neut+mono+eos / lymph" "neut / mono+eos"       "mono / eos"
```

The `contrasts` attribute names each coordinate by the split it
represents. Those labels are used in `summary(fit)` and in the
coordinate rows of
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).

### Rules for a valid partition

- One row per part, named after the parts, and exactly D - 1 columns.
- Each column has at least one `1` and one `-1`.
- The splits must be nested: each split divides a group created by an
  earlier split (or the whole set, for the first). Otherwise the
  balances are not orthogonal, and
  [`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html)
  says so:

``` r

bad <- cbind(c(neut = 1, lymph = -1, mono = 1, eos = 1),
             c(1, -1, 0, 0),           # splits across the first split
             c(0, 0, 1, -1))
rownames(bad) <- parts
comp_sbp_basis(bad)
#> Error: The splits in `partition` are not nested.
```

The column order does not matter for the fit, only for the labels `z1`,
`z2`, … .

## 2. Fit in the balance basis and ask for coordinates

Pass the basis to
[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md).
Rows of the basis are matched to `parts` by name, so the row order of
the partition does not need to match.

``` r

fit_sbp <- fit_comp_animal(dat, parts, ped, basis = Psi_sbp,
                           nitt = 23000, burnin = 3000, thin = 20)
```

`coords = TRUE` adds two kinds of rows:

- `h2_coord[contrast]`: heritability of each balance;
- `rG_coord[contrast1 ~ contrast2]`: genetic correlation between two
  balances.

``` r

s_sbp <- compQG(fit_sbp, seed = 1, coords = TRUE)
s_sbp[grepl("_coord", s_sbp$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> ilr coordinates (basis-dependent)
#>                                          parameter estimate lower upper  ess
#>                    h2_coord[neut+mono+eos / lymph]    0.379 0.287 0.473 1005
#>                          h2_coord[neut / mono+eos]    0.232 0.148 0.314  769
#>                               h2_coord[mono / eos]    0.285 0.191 0.374 1067
#>  rG_coord[neut+mono+eos / lymph ~ neut / mono+eos]    0.552 0.355 0.778  216
#>       rG_coord[neut+mono+eos / lymph ~ mono / eos]    0.586 0.400 0.752  256
#>             rG_coord[neut / mono+eos ~ mono / eos]    0.509 0.298 0.713  243
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

Every other row is unchanged by the choice of basis. In a second fit
with the default basis, the log-ratio and proportion summaries differ
only by Monte Carlo and MCMC noise:

``` r

fit_default <- fit_comp_animal(dat, parts, ped,
                               nitt = 23000, burnin = 3000, thin = 20)
s_def <- compQG(fit_default, seed = 1)
keep <- grepl("^h2_logratio|^h2_prop", s_def$parameter)
data.frame(parameter = s_def$parameter[keep],
           default_basis = round(s_def$estimate[keep], 3),
           balance_basis = round(s_sbp$estimate[match(s_def$parameter[keep],
                                                      s_sbp$parameter)], 3))
#>                  parameter default_basis balance_basis
#> 1  h2_logratio[neut/lymph]         0.520         0.521
#> 2   h2_logratio[neut/mono]         0.165         0.162
#> 3    h2_logratio[neut/eos]         0.315         0.309
#> 4  h2_logratio[lymph/mono]         0.372         0.373
#> 5   h2_logratio[lymph/eos]         0.151         0.151
#> 6    h2_logratio[mono/eos]         0.287         0.285
#> 7            h2_prop[neut]         0.411         0.408
#> 8           h2_prop[lymph]         0.468         0.469
#> 9            h2_prop[mono]         0.188         0.185
#> 10            h2_prop[eos]         0.166         0.161
```

### Reading balance correlations

Balances are log-ratios of geometric means, so `rG_coord` is free of the
unit-sum constraint that distorts `rG_prop`. A genetic correlation of
0.5 between the myeloid/lymphoid balance and the neutrophil/(mono, eos)
balance means that genes that raise the myeloid share relative to
lymphocytes also tend to raise neutrophils within the myeloid group. It
does depend on which balances you chose, so report the partition along
with it.

### Coordinates in the MCMCglmm summary

`summary(fit_sbp)` now has interpretable traits: `z1` is the
myeloid/lymphoid balance, and the key at the end of the summary says so.
Fixed effects on `z1` (for example of a covariate) are effects on that
balance.

``` r

summary(fit_sbp)$Gcovariances[1:3, ]
#>                         post.mean   l-95% CI   u-95% CI  eff.samp
#> traitz1:traitz1.animal 0.18474225 0.12758380 0.23948500 1020.7153
#> traitz2:traitz1.animal 0.06595178 0.04038366 0.09176545  373.2935
#> traitz3:traitz1.animal 0.11266135 0.07317636 0.15684794  301.2307
```

## 3. Coordinates of the default basis

With the default pivot basis, coordinate j contrasts part j with every
part listed after it. Only the first coordinate does not depend on the
order of `parts`; its heritability is that of the centred log-ratio of
the first part, log(neut / g(all parts)). `coords = TRUE` still works,
with a warning:

``` r

s_piv <- compQG(fit_default, seed = 1, coords = TRUE)
#> Warning: Coordinates of the default pivot basis depend on the order of `parts`;
#> see comp_sbp_basis().
s_piv[grepl("^h2_coord", s_piv$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> ilr coordinates (basis-dependent)
#>                        parameter estimate lower upper  ess
#>  h2_coord[neut / lymph+mono+eos]    0.395 0.307 0.499  799
#>       h2_coord[lymph / mono+eos]    0.264 0.188 0.352 1000
#>             h2_coord[mono / eos]    0.287 0.195 0.376  834
#>
#> Monte Carlo seed: 1
```

If one part is of special interest, put it first in `parts` and read the
first coordinate: that is its centred log-ratio, a common way to
describe one part relative to all the others.

## 4. Other ways to supply a basis

`comp_ilr_basis(D, rotation = Q)` returns `pivot %*% Q` for any
orthogonal (D - 1) x (D - 1) matrix `Q`.

``` r

Q <- qr.Q(qr(matrix(rnorm(9), 3)))
Psi_rot <- comp_ilr_basis(4, rotation = Q, parts = parts)
round(crossprod(Psi_rot), 10)
#>    z1 z2 z3
#> z1  1  0  0
#> z2  0  1  0
#> z3  0  0  1
```

Any D x (D - 1) matrix with orthonormal columns that sum to zero is
accepted, including
[`compositions::ilrBase()`](https://rdrr.io/pkg/compositions/man/ilrBase.html)
and
[`compositions::gsi.buildilrBase()`](https://rdrr.io/pkg/compositions/man/gsimerge2signary.html).
Name the rows after the parts.

``` r

V <- compositions::ilrBase(D = 4)
rownames(V) <- parts
fit_comp <- fit_comp_animal(dat, parts, ped, basis = V,
                            nitt = 3000, burnin = 1000, thin = 2)
attr(fit_comp$basis, "contrasts")
#> [1] "lymph / neut"          "mono / neut+lymph"     "eos / neut+lymph+mono"
```

Bases built with a different sign convention (some packages put the
negative group first) only flip the sign of a coordinate; heritabilities
are unchanged and genetic correlations change sign.

## 5. A few log-ratios without a new basis

For one or two contrasts, no new basis or fit is needed. Name them in
`logratios`, with `+` for geometric means of groups:

``` r

s_lr <- compQG(fit_default, seed = 1,
               logratios = c("neut+mono+eos/lymph", "neut/mono+eos"))
s_lr[grepl("neut\\+mono\\+eos/lymph|neut/mono\\+eos", s_lr$parameter), ]
#> Compositional animal model: posterior median and 95% HPD interval
#> Heritabilities are conditional on the fixed effects.
#>
#> Named log-ratios
#>                                         parameter estimate lower upper ess
#>                  h2_logratio[neut+mono+eos/lymph]    0.378 0.291 0.475 849
#>                        h2_logratio[neut/mono+eos]    0.236 0.153 0.318 499
#>  rG_logratio[neut+mono+eos/lymph ~ neut/mono+eos]    0.556 0.323 0.750 204
#>
#> Monte Carlo seed: 1
#> Some effective sample sizes are below 400.
```

These are the same log-ratios as the first two balances, without the
scaling factor, which cancels in heritabilities and correlations. So the
estimates match the `h2_coord` and `rG_coord` rows above up to noise.
Use `logratios` for a few contrasts of interest, and an SBP basis when
you want the full set of D - 1 balances, in the MCMCglmm summary as
well.

## 6. Choosing a partition

A partition based on lineage, function, taxonomy or chemistry is fixed
before seeing the data and gives balances that test a hypothesis. A
partition from the data, such as hierarchical clustering of the
variation matrix or principal balances (Pawlowsky-Glahn et al. 2011),
captures the main patterns of variation, but coordinate-level results
are then exploratory. For a single part of interest, put it first and
use its centred log-ratio (section 3).

Whichever you use, `h2_logratio`, `h2_prop`, `gmax` and the other
default summaries are unaffected, so the choice only changes what the
extra coordinate rows mean.

## References

- Egozcue JJ, Pawlowsky-Glahn V (2005). Groups of parts and their
  balances in compositional data analysis. *Mathematical Geology*
  37:795-828.
  [doi:10.1007/s11004-005-7381-9](https://doi.org/10.1007/s11004-005-7381-9)
- Pawlowsky-Glahn V, Egozcue JJ, Tolosana-Delgado R (2011). Principal
  balances. *Proceedings of CoDaWork 2011*.
