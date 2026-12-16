# Balance basis from a sequential binary partition

Builds an ilr basis whose coordinates are "balances": each one contrasts
one group of parts with another, such as myeloid against lymphoid cells,
then neutrophils against monocytes within the myeloid group. Use it when
each coordinate should answer a question you care about. Then the
heritability of each coordinate, from `compQG(fit, coords = TRUE)`, is
the heritability of that particular split.

## Usage

``` r
comp_sbp_basis(partition)
```

## Arguments

- partition:

  Matrix of `1`, `-1` and `0`, with one row per part (rows named after
  the parts) and `D - 1` columns.

## Value

A `D x (D-1)` basis, like
[`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md),
with the contrast each coordinate represents in
`attr(basis, "contrasts")`.

## Details

The partition is a matrix with one row per part and one column per
split. In each column, `1` marks the parts in the first group, `-1`
those in the second, and `0` the parts not involved in that split. The
splits must be nested: each split divides one group made by an earlier
split, until every part stands alone. With `D` parts there are `D - 1`
splits.

Balance `j` is
`sqrt(r s / (r + s)) * log(g(first group) / g(second group))`, where
`g()` is the geometric mean and `r` and `s` are the group sizes.

## See also

[`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md).

Other composition tools:
[`comp_ilr()`](https://alexisgarretson.com/compQG/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compQG/reference/comp_replace_zeros.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compQG/reference/comp_to_proportion.md)

## Examples

``` r
partition <- cbind(
  myeloid_vs_lymphoid = c(neut = 1, mono = 1, eos = 1, lymph = -1),
  neut_vs_mono_eos    = c(1, -1, -1, 0),
  mono_vs_eos         = c(0, 1, -1, 0))
rownames(partition) <- c("neut", "mono", "eos", "lymph")
basis <- comp_sbp_basis(partition)
attr(basis, "contrasts")
#> [1] "neut+mono+eos / lymph" "neut / mono+eos"       "mono / eos"           
```
