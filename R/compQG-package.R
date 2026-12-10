# Package-level documentation. roxygen turns this block into ?compQG.
# The @importFrom lines are the one place we declare which functions from
# other packages we use; roxygen writes them into NAMESPACE. Inside the
# package code we still call them with `pkg::fun()` where that helps
# readability, which is always safe.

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
#' 1. Check and prepare the composition: [replace_zeros()] if there are zeros.
#' 2. Fit the model: [fit_comp_animal()].
#' 3. Summarise it: [compQG()] for heritabilities and genetic correlations,
#'    `summary()` for the MCMCglmm model on the ilr scale, or
#'    [comp_posterior()] for the full posterior of each summary.
#'
#' [simulate_comp()] generates data with known parameters, for examples,
#' tests and power checks. [comp_ilr()], [comp_ilr_inv()] and [comp_ilr_basis()] give
#' direct access to the transforms.
#'
#' @keywords internal
#' @importFrom stats cov cov2cor median rnorm rmultinom var as.formula
#' @importFrom utils combn
"_PACKAGE"
