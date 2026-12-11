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
  if (length(x$traits)) {
    cat("  Outside traits (joint model): ", paste(x$traits, collapse = ", "),
        "\n", sep = "")
  }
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
  cat("Use compQG() for heritabilities and genetic correlations, and\n",
      "summary() for the MCMCglmm model on the ilr scale.\n", sep = "")
  invisible(x)
}

#' Heritabilities and genetic correlations of a compositional model
#'
#' The main results of a [fit_comp_animal()] fit: posterior median,
#' highest posterior density interval and effective sample size for every
#' summary from [comp_posterior()]. None of them depend on the ilr basis,
#' except the coordinate summaries you can ask for with `coords = TRUE`.
#'
#' The result prints in sections, each under a line that says what its
#' rows mean. It is a data frame with one row per summary, for your own
#' tables and plots.
#'
#' For MCMCglmm's own summary of the model on the ilr scale (DIC, variance
#' components, fixed effects), use `summary(fit)`.
#'
#' @param fit A `comp_animal` object.
#' @param prob Probability mass of the credible interval.
#' @param ... Passed to [comp_posterior()], for example `seed`,
#'   `fixed_variance`, `prop_method`, `n_mc`, `coords` or `logratios`.
#' @return A data frame of class `compQG_summary` with columns
#'   `parameter`, `estimate`, `lower`, `upper` and `ess`. The Monte Carlo
#'   seed is in `attr(x, "seed")`.
#' @export
compQG <- function(fit, prob = 0.95, ...) {
  if (!inherits(fit, "comp_animal")) {
    stop("`fit` must come from fit_comp_animal().", call. = FALSE)
  }
  post <- comp_posterior(fit, ...)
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
  if (!is.null(attr(post, "ages"))) {
    attr(out, "ages") <- attr(post, "ages")
    attr(out, "age_counts") <- fit$age$counts
  }
  if (length(fit$traits)) {
    attr(out, "trait_family") <- stats::setNames(
      if (is.null(fit$trait_family)) rep("gaussian", length(fit$traits))
      else fit$trait_family, fit$traits)
  }
  class(out) <- c("compQG_summary", "data.frame")
  out
}

#' MCMCglmm summary of a compositional animal model
#'
#' Exactly what `summary()` gives for the underlying MCMCglmm model (DIC,
#' variance components and fixed effects, with intervals, effective sample
#' sizes and pMCMC), followed by a key to the coordinates. For
#' heritabilities and genetic correlations of the parts, use [compQG()].
#'
#' @section Reading the output:
#' The model is not fitted to the parts themselves. A composition with `D`
#' parts is mapped to `D - 1` isometric log-ratio (ilr) coordinates, and
#' MCMCglmm models those. In its output they are the "traits" `z1`, `z2`,
#' ..., so a row such as `traitz1:traitz2.animal` is the genetic covariance
#' between coordinates 1 and 2, and `traitz1` in the location effects is
#' the mean of coordinate 1.
#'
#' Each coordinate is a contrast between groups of parts, not a single
#' part. The key printed at the end says which: `z1 = neut / lymph+mono+eos`
#' means that `z1` compares neutrophils with the geometric mean of the
#' other three parts (on the log scale, suitably scaled). With the default
#' pivot basis, coordinate `j` contrasts part `j` with all the parts after
#' it in `parts`, so the coordinates change if you reorder the parts; with
#' [comp_sbp_basis()] they are the balances you chose.
#'
#' That is why these numbers depend on the basis, while everything
#' [compQG()] reports (heritabilities of log-ratios and proportions, genetic
#' correlations, g_max) does not. Use this summary to check the fit itself:
#' convergence, effective sample sizes, and the size and sign of fixed
#' effects. Outside traits fitted with `traits =` appear under their own
#' names after the coordinates, centred and rescaled (see
#' `fit$trait_scaling`).
#'
#' @param object A `comp_animal` object.
#' @param ... Passed to MCMCglmm's summary method.
#' @return MCMCglmm's summary object, with the coordinate key in
#'   `attr(x, "coord_key")`.
#' @export
summary.comp_animal <- function(object, ...) {
  out <- summary(object$model, ...)
  lab <- attr(object$basis, "contrasts")
  if (is.null(lab)) lab <- contrast_labels(object$basis)
  attr(out, "coord_key") <- stats::setNames(lab, colnames(object$basis))
  attr(out, "covariate_scaling") <- object$covariate_scaling
  attr(out, "traits") <- object$traits
  class(out) <- c("summary.comp_animal", class(out))
  out
}

#' @export
print.summary.comp_animal <- function(x, ...) {
  NextMethod()
  key <- attr(x, "coord_key")
  cat("\nilr coordinates (traits): ",
      paste0(names(key), " = ", key, collapse = "; "), "\n", sep = "")
  sc <- attr(x, "covariate_scaling")
  if (length(sc)) {
    cat("Covariate(s) ", paste0("`", names(sc), "`", collapse = ", "),
        " were centred and scaled, so their slopes are per standard ",
        "deviation.\n", sep = "")
  }
  if (length(attr(x, "traits"))) {
    cat("Outside trait(s): ", paste0("`", attr(x, "traits"), "`", collapse = ", "),
        ". Gaussian ones were centred and rescaled before fitting (see ",
        "fit$trait_scaling).\n", sep = "")
  }
  cat("Use compQG(fit) for heritabilities and genetic correlations.\n")
  invisible(x)
}

#' @export
print.compQG_summary <- function(x, digits = 3, ...) {
  cat("Compositional animal model: posterior median and ",
      100 * attr(x, "prob"), "% HPD interval\n", sep = "")
  if (identical(attr(x, "fixed_variance"), "include")) {
    cat("Phenotypic variance includes variance explained by fixed effects.\n")
  } else {
    cat("Heritabilities are conditional on the fixed effects.\n")
  }
  r2 <- x$estimate[grepl("(^|:)R2_fixed_logratio\\[", x$parameter)]
  if (length(r2)) {
    rng <- paste0(format(100 * min(r2), digits = 2), "% to ",
                  format(100 * max(r2), digits = 2), "%")
    msg <- if (identical(attr(x, "fixed_variance"), "include")) {
      paste0("Covariates explain ", rng, " of log-ratio variance (posterior ",
             "medians). Leaving them out of the phenotypic variance ",
             "(fixed_variance = \"exclude\") would divide each log-ratio ",
             "heritability by (1 - that share).")
    } else {
      paste0("Covariates explain ", rng, " of log-ratio variance (posterior ",
             "medians). Counting them in the phenotypic variance ",
             "(fixed_variance = \"include\") would multiply each log-ratio ",
             "heritability by (1 - that share).")
    }
    cat(strwrap(msg, width = getOption("width", 80)), sep = "\n")
  }
  # Group rows by kind (ignoring any "group:" prefix from `by`) and print
  # each group under a short explanation.
  bare <- sub("^[^:\\[]+:", "", x$parameter)
  section <- summary_section(bare)
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)[
    c("parameter", "estimate", "lower", "upper", "ess")]
  for (sec in unique(section[order(match(section, names(summary_sections)))])) {
    cat("\n", paste(strwrap(summary_sections[[sec]],
                             width = getOption("width", 80)),
                     collapse = "\n"), "\n", sep = "")
    print.data.frame(df[section == sec, , drop = FALSE], digits = digits,
                     row.names = FALSE, ...)
  }

  fam <- attr(x, "trait_family")
  if (any(fam != "gaussian")) {
    ng <- fam[fam != "gaussian"]
    msg <- paste0("Trait(s) ", paste0(names(ng), " (", ng, ")", collapse = ", "),
                  " are summarised on the latent scale: log scale for ",
                  "poisson, liability scale for threshold. ",
                  if (any(section == "trait_obs")) paste0(
                    "h2_obs_trait and mean_obs_trait give the observed ",
                    "scale; genetic correlations are the same on both.")
                  else "compQG(fit, observed = TRUE) adds the observed scale.")
    cat("\n", paste(strwrap(msg, width = getOption("width", 80)),
                    collapse = "\n"), "\n", sep = "")
  }
  if (identical(attr(x, "prop_method"), "exact")) {
    cat("\nh2_prop and rG_prop use Monte Carlo draws (seed ", attr(x, "seed"),
        ").\nPass `seed = ", attr(x, "seed"),
        "` to compQG() to get exactly these numbers again.\n", sep = "")
  }
  if (any(x$ess < 400, na.rm = TRUE)) {
    cat("\nSome effective sample sizes are below 400; consider a longer chain.\n")
  }
  invisible(x)
}

# Headings for the printed summary, in printing order (internal).
summary_sections <- c(
  range = paste0("Range of heritability over all log-contrasts. Every ",
                 "log-ratio of parts or groups of parts has a heritability ",
                 "between these two."),
  gmax = paste0("Main axis of genetic variation (g_max): its share of the ",
                "genetic variance, and its loadings on each part (clr ",
                "scale). Parts with the same sign shift together ",
                "genetically, relative to the rest."),
  logratio = "Heritability of each log-ratio, log(a / b).",
  va_logratio = "Additive genetic variance of each log-ratio, log(a / b).",
  other = "Share of each log-ratio's variance due to other random effects.",
  fixed = paste0("Share of each log-ratio's phenotypic variance explained ",
                 "by the covariates (marginal R-squared)."),
  h2_prop = "Heritability of each part's proportion, on the measured scale.",
  rG_prop = paste0("Genetic correlation between proportions. Part of it is ",
                   "forced by the unit sum (when one part rises, the others ",
                   "must fall), so negative values arise even without ",
                   "shared genetics."),
  cross = "Genetic correlation of each log-ratio (and trait) between groups.",
  trait_h2 = "Heritability of each outside trait.",
  trait_obs = paste0("Outside traits on the observed scale (QGglmm): ",
                     "heritability, and the expected count or prevalence."),
  trait_r2 = paste0("Genetic R-squared: the share of each outside trait's ",
                    "genetic variance explained by the composition's genetic ",
                    "values. It summarises the whole composition at once and ",
                    "does not depend on the basis."),
  trait_prop = paste0("Genetic correlation between each outside trait and ",
                      "each part's proportion. Like rG_prop, these are shaped ",
                      "in part by the unit sum: across parts they cannot all ",
                      "have the same sign."),
  trait_lr = paste0("Genetic correlation between each outside trait and each ",
                    "log-ratio, free of the unit-sum constraint."),
  traits = "Genetic correlation between outside traits.",
  user_logratio = paste0("Log-ratios you named: heritability and genetic ",
                         "correlations, free of the unit-sum constraint."),
  coord = paste0("ilr coordinates of your basis: heritability and genetic ",
                 "correlations. These depend on the basis."),
  misc = "Other summaries."
)

summary_section <- function(name) {
  out <- rep("misc", length(name))
  out[name %in% c("h2_min", "h2_max")] <- "range"
  out[name == "gmax_share" | startsWith(name, "gmax[")] <- "gmax"
  out[startsWith(name, "h2_logratio[")] <- "logratio"
  out[startsWith(name, "VA_logratio[")] <- "va_logratio"
  out[startsWith(name, "prop_")] <- "other"
  out[startsWith(name, "R2_fixed_")] <- "fixed"
  out[startsWith(name, "h2_prop[")] <- "h2_prop"
  out[startsWith(name, "rG_prop[")] <- "rG_prop"
  out[grepl("^rG_.+_.+\\[", name) &
        !grepl("^rG_(prop|coord|logratio|prop_trait|logratio_trait)\\[",
               name)] <- "cross"
  out[startsWith(name, "h2_trait[")] <- "trait_h2"
  out[startsWith(name, "R2_genetic[")] <- "trait_r2"
  out[grepl("^(h2|mean)_obs_trait\\[", name)] <- "trait_obs"
  out[startsWith(name, "rG_prop_trait[")] <- "trait_prop"
  out[startsWith(name, "rG_logratio_trait[")] <- "trait_lr"
  out[startsWith(name, "rG_traits[")] <- "traits"
  out[startsWith(name, "rG_logratio[")] <- "user_logratio"
  # h2 of a named log-ratio that is not a plain pair (contains "+")
  out[startsWith(name, "h2_logratio[") & grepl("+", name, fixed = TRUE)] <-
    "user_logratio"
  out[grepl("^(h2|rG)_coord\\[", name)] <- "coord"
  out
}
