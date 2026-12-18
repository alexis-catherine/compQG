
#' compQG: quantitative genetics of compositional traits
#'
#' Fit multivariate animal models to compositional traits on the isometric
#' log-ratio (ilr) scale and report genetic parameters on scales that do not
#' depend on the choice of ilr basis.
#'
#' A composition here is any set of non-negative parts of a whole, with one
#' row per record: proportions, percentages, or counts whose totals differ
#' between individuals. Only the ratios between parts carry information, so
#' every function first rescales ("closes") each row to sum to 1. When it
#' has to rescale, it warns and reports the range of the row sums, so that a
#' part left out by mistake does not go unnoticed.
#'
#' A typical workflow:
#' 1. Check and prepare the composition: [comp_replace_zeros()] if there are zeros.
#' 2. Fit the model: [fit_comp_animal()].
#' 3. Summarise it: [compQG()] for heritabilities and genetic correlations,
#'    `summary()` for the MCMCglmm model on the ilr scale, or
#'    [comp_posterior()] for the full posterior of each summary.
#'
#' [simulate_comp()] generates data with known parameters, for examples,
#' tests and power checks. [comp_ilr()], [comp_ilr_inv()] and [comp_ilr_basis()] give
#' direct access to the transforms.
#'
#' @section Articles:
#' Each is installed as a vignette and is also on the package website.
#' * `vignette("compQG")`: get started, a complete analysis in five steps.
#' * `vignette("compositional-primer", package = "compcore")`: closure, log-ratios, ilr
#'   coordinates, bases and zeros.
#' * `vignette("reading-output")`: every row of [compQG()], the log-ratio
#'   and proportion scales, plots and tidy output.
#' * `vignette("custom-bases")`: balances from a sequential binary
#'   partition, and their heritabilities.
#' * `vignette("priors-convergence")`: priors, diagnostics, how long to run
#'   and what to report.
#' * `vignette("model-extensions")`: covariates, random effects, sexes and
#'   maternal effects.
#' * `vignette("repeated-measures")`: repeatability, and random regression
#'   on age.
#' * `vignette("outside-traits")`: joint models with continuous, count and
#'   binary traits.
#' * `vignette("case-study")`: milk composition from raw data to results.
#' * `vignette("troubleshooting")`: errors, warnings and what to do.
#'
#' @keywords internal
#' @importFrom stats cov cov2cor median rnorm rmultinom var as.formula
#' @importFrom utils combn
"_PACKAGE"
