# True genetic parameters for a simulated composition

Parameters are built on a log-amount scale, where "no pleiotropy among
parts" has a clear meaning, then mapped to ilr coordinates.

## Usage

``` r
comp_params(
  centre = c(0.45, 0.3, 0.2, 0.05),
  h2 = 0.3,
  var_amount = 0.5,
  structure = c("indep", "pleio"),
  factor_share = 0.6,
  hetero = TRUE,
  basis = NULL
)
```

## Arguments

- centre:

  Centre composition (length `D`, sums to 1). Optionally named; the
  names become part names.

- h2:

  Average heritability of the log-amounts.

- var_amount:

  Average phenotypic variance of the log-amounts.

- structure:

  `"indep"`: independent genetic effects on each log-amount. `"pleio"`:
  adds one shared genetic factor with loadings of alternating sign.

- factor_share:

  For `"pleio"`, the share of each part's genetic variance due to the
  shared factor.

- hetero:

  If `TRUE`, heritability and variance vary across parts (linear ramps
  of +/-50%), so the leading genetic direction is defined. With `FALSE`
  and `"indep"`, every log-contrast has the same heritability.

- basis:

  ilr basis used for the returned coordinates.

## Value

A list of class `comp_params` with `mu` (ilr-scale mean), `VA` and `VR`
(ilr-scale additive genetic and residual covariances), `basis`, and
`centre`.

## See also

Other simulation:
[`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md),
[`simulate_pedigree()`](https://alexisgarretson.com/compQG/reference/simulate_pedigree.md),
[`simulate_trait()`](https://alexisgarretson.com/compQG/reference/simulate_trait.md)

## Examples

``` r
tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.15, d = 0.05))
tp$VA
#>              z1           z2           z3
#> z1  0.118055556 -0.003928371 -0.006804138
#> z2 -0.003928371  0.140277778 -0.009622504
#> z3 -0.006804138 -0.009622504  0.129166667
```
