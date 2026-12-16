# Plot a compositional animal model

Summarises the fit with
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md) and
plots the result with
[`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md),
or draws MCMC traces with `type = "trace"`. To make several plots from
one fit, call `s <- compQG(fit)` once and plot `s`: each `plot(fit)`
call recomputes the summaries.

## Usage

``` r
# S3 method for class 'comp_animal'
plot(x, type = NULL, sections = NULL, parameters = NULL, cols = NULL, ...)
```

## Arguments

- x:

  A `comp_animal` fit from
  [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md).

- type:

  `"forest"`, `"gmax"`, `"partition"`, `"age"`, or `"trace"` for trace
  and density plots of the variance components (`VCV`) and fixed effects
  (`Sol`). Default: `"age"` for a random regression model, otherwise
  `"forest"`.

- sections, parameters, cols:

  Passed to
  [`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md).

- ...:

  Passed to
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
  for example `seed`, `ages`, `prop_method` or `observed`.

## Value

For summary plots, the
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
summary, invisibly, so it can be reused; for `"trace"`, `x`, invisibly.

## See also

Other results:
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md),
[`plot.compQG_summary()`](https://alexisgarretson.com/compQG/reference/plot.compQG_summary.md),
[`summary.comp_animal()`](https://alexisgarretson.com/compQG/reference/summary.comp_animal.md),
[`tidy.comp_animal()`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)
