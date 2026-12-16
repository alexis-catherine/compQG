# Plot prior against posterior

Overlays the prior (grey) and posterior (orange) density of each chosen
summary.

## Usage

``` r
# S3 method for class 'comp_prior_check'
plot(x, parameters = NULL, max_panels = 12, ...)
```

## Arguments

- x:

  A `comp_prior_check` from
  [`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md).

- parameters:

  Regular expression choosing the summaries. Default: log-ratio and
  trait heritabilities, and maternal shares.

- max_panels:

  At most this many panels.

- ...:

  Not used.

## Value

`x`, invisibly.

## See also

Other convergence and prior checks:
[`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md),
[`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md),
[`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md),
[`comp_prior_sensitivity()`](https://alexisgarretson.com/compQG/reference/comp_prior_sensitivity.md)
