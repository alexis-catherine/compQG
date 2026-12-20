# Changelog

## compQG 0.0.0.9000

### compcore

- Needs compcore 0.0.0.9002.
  [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html)
  gains `below_delta`, which also replaces values below `delta`, for
  estimated proportions that have near-zeros but no exact zeros; the
  troubleshooting article says when to use it. compcore also adds
  `comp_vc_summary()`, which gives trace heritability, the heritability
  range, g_max and pairwise log-ratio summaries from any `VA` and `VR`,
  for use outside MCMCglmm.

- [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
  now stops before MCMCglmm, with a message that says what is wrong,
  when two parts are proportional to each other or every record has the
  same composition (before, the first fitted silently with near-zero
  genetic variance for every coordinate, and the second failed inside
  MCMCglmm), when `parts` has duplicates, when there are only two parts,
  or when there are fewer than 10 records. Fewer than 30 records gives a
  warning. It needs compcore 0.0.0.9001, whose input checks also catch
  infinite values, all-zero rows, a bad `delta` and duplicated part
  names.

- Transforms, zero replacement, input checks and log-ratio summaries now
  come from the compcore package, which compQG shares with qtl2comp.
  [`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.html),
  [`comp_ilr_inv()`](https://alexisgarretson.com/compcore/reference/comp_ilr.html),
  [`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html),
  [`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html),
  [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html)
  and
  [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.html)
  are re-exported, so existing code runs unchanged. The compositional
  data primer moves to compcore:
  [`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html).

### New features

- [`comp_age_models()`](https://alexisgarretson.com/compQG/reference/comp_age_models.md)
  refits a random regression model for each genetic and
  permanent-environment polynomial degree, with and without residual
  matrices by age class, and ranks the fits by a DIC that integrates out
  the random effects (MCMCglmm’s own DIC conditions on them and favours
  overly rich models).
- [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
  gains `age_bin`, which rounds ages to a bin width such as 1, 5 or 10
  before fitting, and `age_mean_order` for the degree of the fixed mean
  curve. `age_order` now accepts 0 and two values (genetic, permanent
  environment).
- [`simulate_comp()`](https://alexisgarretson.com/compQG/reference/simulate_comp.md)
  simulates repeated records (`n_records`, `VPE`), random regression on
  age (`ages`, `VA_slope`), and groups such as the sexes (`groups`,
  `rG_groups`), and attaches the true values of the matching
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
  summaries as `attr(x, "truth")`.
- With `maternal = TRUE`,
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
  reports the total heritability of each log-ratio,
  `h2_total_logratio[a/b]` = (V_A + 0.5 V_M) / V_P.
- [`comp_posterior()`](https://alexisgarretson.com/compQG/reference/comp_posterior.md)
  and
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
  gain `cores`, to spread the loop over posterior draws across
  processes. Each draw has its own seed, so results do not depend on
  `cores`.
- [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
  gains `threshold_prior`. The default, `"probit"`, gives the means of
  threshold traits a weakly informative normal prior instead of a flat
  one, and keeps their working-parameter variance at 1. `"same"`
  restores the earlier behaviour.

### Changes

- [`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md),
  [`comp_prior_sensitivity()`](https://alexisgarretson.com/compQG/reference/comp_prior_sensitivity.md)
  and
  [`comp_prior_check()`](https://alexisgarretson.com/compQG/reference/comp_prior_check.md)
  default to `seed = NULL`: a seed is drawn at random, stored in the
  result and printed, as in
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).
- [`comp_gelman()`](https://alexisgarretson.com/compQG/reference/comp_gelman.md)
  defaults to `cores = getOption("mc.cores", 2L)`. Its pooled fit
  remembers where each chain starts, so
  [`comp_diagnostics()`](https://alexisgarretson.com/compQG/reference/comp_diagnostics.md)
  and
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
  add effective sample sizes over chains and run autocorrelation and
  Heidelberger-Welch tests within chains.
- One effective-sample-size threshold, 400, everywhere:
  `comp_diagnostics(ess_min = 400)` and the warning printed by
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md).
- Random regression:
  [`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
  checks that MCMCglmm returns the coefficients in the expected order,
  stops with a clear message when an `age_breaks` class has no records
  or when `age_breaks` or `age_order` is given without `age`, and warns
  when few records fall at either end of the age range.
- `check_pedigree()` stops when an individual is listed as both a dam
  and a sire, or as its own parent.
- Documentation: threshold traits have zero residual covariance with
  each other; the direct-maternal covariance is assumed zero (with a way
  to check it); simulation figures in the help are flagged as coming
  from few replicates.

### Renamed

- `to_proportion_scale()` is now
  [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.html)
  and `replace_zeros()` is now
  [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html),
  so every function except
  [`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
  itself starts with `comp_`, `fit_` or `simulate_`.
