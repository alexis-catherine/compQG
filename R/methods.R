# S3 methods, so a comp_animal fit behaves like other R model objects.
# A method is just a function named generic.class; `@export` on it makes
# roxygen register it with S3method() in NAMESPACE.

#' @export
print.comp_animal <- function(x, ...) {
  S <- nrow(x$model$VCV)
  cat("Compositional animal model (ilr scale, MCMCglmm)\n")
  cat("  Parts (", length(x$parts), "): ", paste(x$parts, collapse = ", "),
      "\n", sep = "")
  cat("  Records: ", x$n_records, " on ", x$n_individuals,
      " individuals\n", sep = "")
  if (length(x$covariates)) {
    cat("  Covariates: ", paste(x$covariates, collapse = ", "), "\n", sep = "")
  }
  if (!is.null(x$by)) {
    cat("  Groups (", x$by, "): ", paste0(x$levels, " (", table(x$groups), ")",
                                         collapse = ", "), "\n", sep = "")
  }
  cat("  Variance components: ", paste(x$components, collapse = ", "),
      "\n", sep = "")
  cat("  Posterior draws kept: ", S, "\n", sep = "")
  cat("Use summary() for heritabilities and genetic correlations.\n")
  invisible(x)
}

#' Summarise a compositional animal model
#'
#' Posterior median, highest posterior density interval and effective
#' sample size for every summary from [comp_posterior()].
#'
#' @param object A `comp_animal` object.
#' @param prob Probability mass of the credible interval.
#' @param ... Passed to [comp_posterior()], for example `seed`,
#'   `fixed_variance`, `prop_method` or `n_mc`.
#' @return A data frame of class `summary.comp_animal` with columns
#'   `parameter`, `estimate`, `lower`, `upper` and `ess`. The Monte Carlo
#'   seed is in `attr(x, "seed")`.
#' @export
summary.comp_animal <- function(object, prob = 0.95, ...) {
  post <- comp_posterior(object, ...)
  hpd <- coda::HPDinterval(post, prob = prob)
  out <- data.frame(parameter = colnames(post),
                    estimate = apply(post, 2, median),
                    lower = hpd[, "lower"], upper = hpd[, "upper"],
                    ess = as.numeric(coda::effectiveSize(post)),
                    row.names = NULL, stringsAsFactors = FALSE)
  attr(out, "prob") <- prob
  attr(out, "seed") <- attr(post, "seed")
  attr(out, "prop_method") <- attr(post, "prop_method")
  attr(out, "fixed_variance") <- attr(post, "fixed_variance")
  class(out) <- c("summary.comp_animal", "data.frame")
  out
}

#' @export
print.summary.comp_animal <- function(x, digits = 3, ...) {
  cat("Posterior median and ", 100 * attr(x, "prob"), "% HPD interval\n\n",
      sep = "")
  print.data.frame(x, digits = digits, row.names = FALSE, ...)
  if (identical(attr(x, "fixed_variance"), "include")) {
    cat("\nPhenotypic variance includes variance explained by fixed effects.\n")
  }
  if (identical(attr(x, "prop_method"), "exact")) {
    cat("\nh2_prop and rG_prop use Monte Carlo draws (seed ", attr(x, "seed"),
        ").\nPass `seed = ", attr(x, "seed"),
        "` to summary() to get exactly these numbers again.\n", sep = "")
  }
  if (any(x$ess < 400, na.rm = TRUE)) {
    cat("\nSome effective sample sizes are below 400; consider a longer chain.\n")
  }
  invisible(x)
}
