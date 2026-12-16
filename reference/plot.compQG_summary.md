# Plot heritabilities, genetic correlations and g_max

Plots a
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
summary with base graphics.

## Usage

``` r
# S3 method for class 'compQG_summary'
plot(
  x,
  type = c("forest", "gmax", "partition", "age"),
  sections = NULL,
  parameters = NULL,
  cols = NULL,
  ...
)
```

## Arguments

- x:

  A `compQG_summary` from
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).

- type:

  `"forest"`, `"gmax"`, `"partition"` or `"age"`.

- sections:

  For `type = "forest"`, which kinds of summary to show, one panel each.
  Names as in the printed summary: `"logratio"` (log-ratio h2),
  `"total"` (total heritability with maternal effects), `"h2_prop"`,
  `"rG_prop"`, `"range"`, `"fixed"`, `"other"`, `"cross"`, `"trait_h2"`,
  `"trait_obs"`, `"trait_r2"`, `"trait_prop"`, `"trait_lr"`, `"traits"`,
  `"user_logratio"`, `"coord"`. The default shows log-ratio
  heritabilities and, when the model has outside traits, their
  heritability and their genetic correlations with the log-ratios.

- parameters:

  Optional regular expression; only rows whose parameter name matches
  are shown. For `type = "partition"` and `"age"`, matched against the
  log-ratio, such as `"neut/lymph"`.

- cols:

  Colours: one per group in a `by` model, or one per part for
  `type = "gmax"`. Default: Okabe-Ito.

- ...:

  Passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  for each panel.

## Value

`x`, invisibly.

## Details

- `type = "forest"`: posterior medians with credible intervals, one
  panel per kind of summary (see `sections`). In a model with `by`, each
  group gets its own colour.

- `type = "gmax"`: the loadings of the main axis of genetic variation on
  each part (clr scale), with credible intervals. Parts that load with
  the same sign shift together genetically, relative to the rest.

- `type = "partition"`: stacked bars of the share of each log-ratio's
  variance due to each component: additive genetic (h2), each extra
  random effect (such as `maternal`, `permanent` or a batch), the
  covariates when `fixed_variance = "include"`, and the residual. In a
  model with `by` or `age`, one panel per log-ratio with a bar per group
  or age.

- `type = "age"`: for a random regression model
  (`fit_comp_animal(age = )`), the additive genetic variance
  (`VA_logratio`) and heritability of each log-ratio against age, with
  credible bands and the number of records at each age.

Colours come from the Okabe-Ito palette, which stays distinct with the
common forms of colour blindness.

## See also

Other results:
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md),
[`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md),
[`plot.comp_animal()`](https://alexisgarretson.com/compQG/reference/plot.comp_animal.md),
[`summary.comp_animal()`](https://alexisgarretson.com/compQG/reference/summary.comp_animal.md),
[`tidy.comp_animal()`](https://alexisgarretson.com/compQG/reference/tidy.comp_animal.md)

## Examples

``` r
# \donttest{
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 200, n_sires = 20)
dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
fit <- fit_comp_animal(dat, c("a", "b", "c"), ped,
                       nitt = 3000, burnin = 1000, thin = 10)
s <- compQG(fit, seed = 1)
plot(s)

plot(s, sections = c("logratio", "h2_prop", "rG_prop"))

plot(s, type = "gmax")

# }
```
