# Isometric log-ratio transform and its inverse

`comp_ilr()` maps proportions to ilr coordinates; `comp_ilr_inv()` maps
them back. The basis is stored as the `"basis"` attribute of the result
of `comp_ilr()`, so `comp_ilr_inv(comp_ilr(Y))` needs no extra
arguments.

## Usage

``` r
comp_ilr(Y, basis = NULL)

comp_ilr_inv(Z, basis = attr(Z, "basis"))
```

## Arguments

- Y:

  Matrix or data frame of parts (proportions, percentages or counts),
  one row per individual and one column per part. Each row is rescaled
  to sum to 1; a warning reports the range of the row sums when that
  changes anything. Zeros are not allowed (see
  [`comp_replace_zeros()`](https://alexisgarretson.com/compQG/reference/comp_replace_zeros.md)).

- basis:

  A basis from
  [`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md).
  Defaults to the pivot basis. If its rows are named, they are matched
  to the columns of `Y` by name, and names that do not match are an
  error. Row names 1, 2, ... (as from
  [`compositions::ilrBase()`](https://rdrr.io/pkg/compositions/man/ilrBase.html))
  count as no names.

- Z:

  Matrix (or vector, for one individual) of ilr coordinates.

## Value

`comp_ilr()`: an `n x (D-1)` matrix with attribute `"basis"`.
`comp_ilr_inv()`: an `n x D` matrix of proportions.

## See also

[`vignette("compositional-primer")`](https://alexisgarretson.com/compQG/articles/compositional-primer.md).

Other composition tools:
[`comp_ilr_basis()`](https://alexisgarretson.com/compQG/reference/comp_ilr_basis.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compQG/reference/comp_replace_zeros.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compQG/reference/comp_sbp_basis.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compQG/reference/comp_to_proportion.md)

## Examples

``` r
Y <- rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8))
Z <- comp_ilr(Y)
Z
#>              z1         z2
#> [1,]  0.5826178  0.2867071
#> [2,] -0.8489285 -1.4703872
#> attr(,"basis")
#>            z1         z2
#> p1  0.8164966  0.0000000
#> p2 -0.4082483  0.7071068
#> p3 -0.4082483 -0.7071068
#> attr(,"basis")attr(,"contrasts")
#> [1] "p1 / p2+p3" "p2 / p3"   
comp_ilr_inv(Z)
#>       p1  p2  p3
#> [1,] 0.5 0.3 0.2
#> [2,] 0.1 0.1 0.8
```
