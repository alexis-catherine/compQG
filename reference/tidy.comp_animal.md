# Tidy a compositional animal model

Methods for the `tidy()` generic from the generics package (used by
broom): one row per summary, with columns `term`, `estimate` (posterior
median), `conf.low`, `conf.high` (highest posterior density interval),
`ess`, `section` (the kind of summary, as in the printed output) and
`group` (the `by` group, or `NA`).

## Usage

``` r
# S3 method for class 'comp_animal'
tidy(x, conf.level = 0.95, ...)

# S3 method for class 'compQG_summary'
tidy(x, ...)
```

## Arguments

- x:

  A `comp_animal` fit, or a summary from
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).

- conf.level:

  Probability mass of the interval. For a summary, its own level is
  used.

- ...:

  Passed to
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
  for example `seed`, `coords` or `observed`.

## Value

A data frame (a tibble if the tibble package is installed).

## See also

Other results:
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md),
[`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md),
[`plot.comp_animal()`](https://alexisgarretson.com/compQG/reference/plot.comp_animal.md),
[`summary.comp_animal()`](https://alexisgarretson.com/compQG/reference/summary.comp_animal.md)
