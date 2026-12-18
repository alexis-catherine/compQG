#' Compare random regression models of different degree
#'
#' Refits a random regression model ([fit_comp_animal()] with `age`) for
#' every combination of genetic and permanent-environment polynomial
#' degree, with and without residual matrices by age class, and ranks the
#' fits by DIC. All fits share the same fixed mean curve, of degree
#' `max(orders, permanent_orders)` unless the fit already has a higher one,
#' so their DIC values are comparable.
#'
#' The DIC here integrates out the random effects (the marginal
#' likelihood, as in REML-based comparisons), computed from `n_draws`
#' posterior draws. The DIC that MCMCglmm reports conditions on the random
#' effects instead and picks overly rich random regressions. Treat
#' differences under about 5 as ties and prefer the simpler model, and
#' check that a higher degree changes the curves of
#' `plot(compQG(fit), type = "age")` where there are records, not just at
#' the ends of the age range.
#'
#' @param fit A random regression fit from [fit_comp_animal()] with `age`.
#' @param orders Genetic polynomial degrees to try (0 to 3). Degree 0 means
#'   no genotype-by-age interaction.
#' @param permanent_orders Permanent-environment degrees to try, for fits
#'   with `repeated = TRUE`.
#' @param residual Also refit with one residual matrix when the fit has
#'   `age_breaks`, and with residual matrices by age class when `age_breaks`
#'   is given here.
#' @param age_breaks Break points for the residual age classes. Default:
#'   those of `fit`.
#' @param n_draws Number of posterior draws used for each DIC.
#' @param cores Number of models to fit at once (forked processes, so one
#'   at a time on Windows).
#' @return An object of class `comp_age_models`: a list with `table` (one
#'   row per model, best first, with the degrees, residual structure,
#'   number of covariance parameters, marginal DIC, pD and the difference
#'   from the lowest DIC), `best` (the fit with the lowest DIC) and `fits` (all
#'   fits, in the order of `table`).
#' @seealso `vignette("repeated-measures")`.
#' @inheritParams comp_posterior
#' @export
#' @examples
#' \donttest{
#' # A small example that runs in a few seconds. For real data, use more
#' # iterations and the default degrees.
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
#' dat <- simulate_comp(ped, comp_params(centre = c(0.5, 0.3, 0.2)),
#'                      n_records = 3, ages = 1:3, VA_slope = diag(0.1, 2))
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3"),
#'                        pedigree = ped, repeated = TRUE, age = "age",
#'                        nitt = 1000, burnin = 500, thin = 1)
#' cmp <- comp_age_models(fit, orders = 0:1, permanent_orders = 0)
#' cmp
#' compQG(cmp$best, n_mc = 200)
#' }
comp_age_models <- function(fit, orders = 0:2, permanent_orders = orders,
                            residual = TRUE, age_breaks = fit$age$breaks,
                            n_draws = 100, cores = 1, seed = NULL) {
  check_fit(fit)
  if (is.null(fit$age)) {
    stop("`fit` is not a random regression model; fit it with `age`.",
         call. = FALSE)
  }
  if (!all(c(orders, permanent_orders) %in% 0:3)) {
    stop("Degrees must be 0, 1, 2 or 3.", call. = FALSE)
  }
  seed <- pick_seed(seed)
  repeated <- isTRUE(fit$inputs$repeated)
  if (!repeated) permanent_orders <- NA
  breaks <- if (is.null(age_breaks)) list(NULL) else
    if (residual) list(NULL, age_breaks) else list(age_breaks)
  grid <- expand.grid(genetic = sort(unique(orders)),
                      permanent = sort(unique(permanent_orders)),
                      classes = seq_along(breaks))
  mean_order <- max(c(orders, permanent_orders, fit$age$orders[["mean"]], 1),
                    na.rm = TRUE)

  res <- run_parallel(nrow(grid), function(i) {
    g <- grid[i, ]
    ord <- if (repeated) c(g$genetic, g$permanent) else g$genetic
    f <- withr::with_seed((seed + i) %% .Machine$integer.max,
                          refit(fit, age_order = ord,
                                age_mean_order = mean_order,
                                age_breaks = breaks[[g$classes]]))
    list(fit = f, dic = marginal_dic(f, n_draws))
  }, cores)
  fits <- lapply(res, `[[`, "fit")

  n_par <- vapply(fits, function(f) {
    sum(ifelse(f$structures == "idv", 1, f$dims * (f$dims + 1) / 2))
  }, numeric(1))
  dic <- vapply(res, function(r) r$dic[["DIC"]], numeric(1))
  pd <- vapply(res, function(r) r$dic[["pD"]], numeric(1))
  tab <- data.frame(genetic = grid$genetic,
                    permanent = grid$permanent,
                    residual = ifelse(grid$classes == 2 |
                                        (length(breaks) == 1 &&
                                           !is.null(breaks[[1]])),
                                      "by age class", "one"),
                    n_par = n_par, DIC = dic, pD = pd,
                    dDIC = dic - min(dic), stringsAsFactors = FALSE)
  if (!repeated) tab$permanent <- NULL
  o <- order(tab$DIC)
  tab <- tab[o, ]
  rownames(tab) <- NULL
  out <- list(table = tab, best = fits[[o[1]]], fits = fits[o],
              mean_order = mean_order, seed = seed)
  class(out) <- "comp_age_models"
  out
}

#' @export
print.comp_age_models <- function(x, digits = 1, ...) {
  cat("Random regression models ranked by DIC (mean curve of degree ",
      x$mean_order, ")\n\n", sep = "")
  tab <- x$table
  tab[c("DIC", "pD", "dDIC")] <- round(tab[c("DIC", "pD", "dDIC")], digits)
  print.data.frame(tab, row.names = FALSE)
  cat("\nSeed: ", x$seed, "\n", sep = "")
  invisible(x)
}
