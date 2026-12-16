# Replace zeros in a composition

Two methods are available.

## Usage

``` r
comp_replace_zeros(Y, delta = 0.001, method = c("multiplicative", "squeeze"))
```

## Arguments

- Y:

  Matrix or data frame of parts (proportions, percentages or counts).
  Each row is first rescaled to sum to 1, with a warning when that
  changes anything.

- delta:

  Replacement value on the proportion scale, for
  `method = "multiplicative"`.

- method:

  `"multiplicative"` or `"squeeze"`.

## Value

A matrix of proportions with no zeros.

## Details

- `"multiplicative"` (Martin-Fernandez et al. 2003): each zero becomes
  `delta`, and the non-zero parts in that row are shrunk so the row
  still sums to 1. Ratios among the non-zero parts are unchanged, and
  rows without zeros are left alone.

- `"squeeze"` (Smithson and Verkuilen 2006, the "lemon squeezer"): every
  row, with or without zeros, is moved slightly toward the equal
  composition, `y' = (y (N - 1) + 1/D) / N`, where `N` is the number of
  rows and `D` the number of parts. For two parts this is exactly their
  `(y (N - 1) + 1/2) / N`. It needs no tuning value, but it changes the
  ratios among non-zero parts, and the amount of change depends on how
  many rows are in `Y`, so the same individual gets a different value if
  the data set grows. Apply it once to the full data set.

Either choice affects log-ratios that involve the replaced parts, so it
is worth checking that conclusions are stable across methods and values
of `delta`.

## See also

[`vignette("compositional-primer")`](https://alexisgarretson.com/compQG/articles/compositional-primer.md),
section 7, and
[`vignette("troubleshooting")`](https://alexisgarretson.com/compQG/articles/troubleshooting.md).

Other composition tools:
[`comp_ilr()`](https://alexisgarretson.com/compQG/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compQG/reference/comp_sbp_basis.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compQG/reference/comp_to_proportion.md)

## Examples

``` r
Y <- rbind(c(0.6, 0.4, 0), c(0.2, 0.3, 0.5))
comp_replace_zeros(Y, delta = 1e-3)
#> Replacing 1 zeros in 1 rows (p3: 1).
#>          p1     p2    p3
#> [1,] 0.5994 0.3996 0.001
#> [2,] 0.2000 0.3000 0.500
comp_replace_zeros(Y, method = "squeeze")
#> Replacing 1 zeros in 1 rows (p3: 1).
#>             p1        p2        p3
#> [1,] 0.4666667 0.3666667 0.1666667
#> [2,] 0.2666667 0.3166667 0.4166667
```
