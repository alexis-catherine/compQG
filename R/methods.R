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
#' @return A data frame of class `compQG_summary`, one row per summary,
#'   with columns:
#'   * `parameter`: the summary's name (see below);
#'   * `estimate`: posterior median;
#'   * `lower`, `upper`: highest posterior density interval with mass
#'     `prob`;
#'   * `ess`: effective sample size of the summary's posterior draws.
#'     `compQG()` warns when any is below 400.
#'
#'   Attributes: `prob`, `seed` (the Monte Carlo seed, so `seed = ` gives
#'   the same numbers again), `prop_method`, `fixed_variance`, and for
#'   random regression fits `ages` and `age_counts`.
#'
#'   Parameter names. Always: `h2_min` and `h2_max` (least and most
#'   heritable log-contrast), `gmax_share` and `gmax[part]` (leading
#'   genetic axis and its clr loadings), `h2_logratio[a/b]`
#'   (heritability of log(a / b)), `VA_logratio[a/b]` (its additive
#'   genetic variance, which is mean-standardised because log-ratios are
#'   on the log scale, so it is an evolvability), `h2_prop[part]`,
#'   `CVA_prop[part]` (coefficient of additive genetic variation of the
#'   proportion, in percent) and `rG_prop[a/b]` (genetic correlation on
#'   the proportion scale).
#'   Depending on the model: `R2_fixed_logratio[a/b]` (covariates),
#'   `prop_<effect>_logratio[a/b]` (random effects, `repeated`,
#'   `maternal`), `h2_total_logratio[a/b]` (`maternal`),
#'   `rep_logratio[a/b]`, `rep_prop[part]` and `rep_coord[...]`
#'   (repeatability, with `repeated`), group prefixes `F:` and
#'   `rG_F_M[a/b]` (`by`), age prefixes `age=t:` and
#'   `rG_age=s_age=t[a/b]` (`age`), `h2_trait[x]`, `R2_genetic[x]`,
#'   `rG_prop_trait[x ~ part]`, `rG_logratio_trait[x ~ a/b]` and
#'   `rG_traits[x ~ y]` (`traits`), `h2_obs_trait[x]` and
#'   `mean_obs_trait[x]` (`observed = TRUE`), `rG_logratio[... ~ ...]`
#'   (`logratios`), and `h2_coord[...]`, `rG_coord[... ~ ...]`
#'   (`coords = TRUE`). `vignette("reading-output")` explains each.
#' @examples
#' # A deliberately tiny chain, so the example runs in seconds; see
#' # vignette("priors-convergence") for chain lengths to use in practice.
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.15,
#'                                         d = 0.05)))
#' fit <- fit_comp_animal(dat, parts = c("a", "b", "c", "d"),
#'                        pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
#' s <- compQG(fit, seed = 1, prop_method = "delta")
#' s
#' s[grepl("^h2_prop", s$parameter), ]      # it is a data frame
#'
#' # Genetic correlations between log-ratios you name, free of the unit sum
#' compQG(fit, seed = 1, prop_method = "delta",
#'        logratios = c("a/d", "b/d", "c/d"))
#' @seealso `vignette("reading-output")`, which explains every row.
#' @family results
#' @export
compQG <- function(fit, prob = 0.95, ...) {
  check_fit(fit)
  post <- comp_posterior(fit, ...)
  hpd <- coda::HPDinterval(post, prob = prob)
  out <- data.frame(parameter = colnames(post),
                    estimate = apply(post, 2, median),
                    lower = hpd[, "lower"], upper = hpd[, "upper"],
                    ess = as.numeric(coda::effectiveSize(
                      split_chains(post, fit$chain_lengths))),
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
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
#' summary(fit)
#' @family results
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
    cat("Scaled covariates (slopes per SD): ",
        paste0("`", names(sc), "`", collapse = ", "), "\n", sep = "")
  }
  if (length(attr(x, "traits"))) {
    cat("Outside traits (Gaussian ones rescaled, see fit$trait_scaling): ",
        paste0("`", attr(x, "traits"), "`", collapse = ", "), "\n", sep = "")
  }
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
    cat("Covariates explain ", format(100 * min(r2), digits = 2), "% to ",
        format(100 * max(r2), digits = 2), "% of log-ratio variance.\n",
        sep = "")
  }
  # Print rows by section, ignoring any "group:" prefix.
  bare <- sub("^[^:\\[]+:", "", x$parameter)
  section <- summary_section(bare)
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)[
    c("parameter", "estimate", "lower", "upper", "ess")]
  for (sec in unique(section[order(match(section, names(summary_sections)))])) {
    cat("\n", summary_sections[[sec]], "\n", sep = "")
    print.data.frame(df[section == sec, , drop = FALSE], digits = digits,
                     row.names = FALSE, ...)
  }

  notes <- character()
  fam <- attr(x, "trait_family")
  if (any(fam != "gaussian")) {
    ng <- fam[fam != "gaussian"]
    notes <- c(notes, paste0(
      "Latent scale: ", paste0(names(ng), " (", ng, ")", collapse = ", "),
      if (!any(section == "trait_obs")) "; observed = TRUE adds the observed scale",
      "."))
  }
  if (identical(attr(x, "prop_method"), "exact")) {
    notes <- c(notes, paste0("Monte Carlo seed: ", attr(x, "seed")))
  }
  if (any(x$ess < ess_threshold, na.rm = TRUE)) {
    notes <- c(notes, paste0("Some effective sample sizes are below ",
                             ess_threshold, "."))
  }
  if (length(notes)) cat("\n", paste0(notes, "\n"), sep = "")
  invisible(x)
}

# Headings for the printed summary, in printing order.
summary_sections <- c(
  range = "Range of h2 over all log-contrasts",
  gmax = "Leading genetic axis: share of genetic variance, clr loadings",
  logratio = "Heritability of log-ratios",
  total = "Total heritability of log-ratios, (V_A + V_M / 2) / V_P",
  va_logratio = "Evolvability: V_A of log-ratios (mean-standardised) and CV_A (%) of proportions",
  other = "Variance shares of other random effects",
  fixed = "Variance share explained by covariates",
  h2_prop = "Heritability of proportions",
  repeatability = "Repeatability",
  rG_prop = "Genetic correlations of proportions (shaped by the unit sum)",
  cross = "Genetic correlations between groups or ages",
  trait_h2 = "Heritability of outside traits",
  trait_obs = "Outside traits on the observed scale",
  trait_r2 = "Share of trait genetic variance explained by the composition",
  trait_prop = "Genetic correlations of traits with proportions",
  trait_lr = "Genetic correlations of traits with log-ratios",
  traits = "Genetic correlations between outside traits",
  user_logratio = "Named log-ratios",
  coord = "ilr coordinates (basis-dependent)",
  misc = "Other summaries"
)

summary_section <- function(name) {
  out <- rep("misc", length(name))
  out[name %in% c("h2_min", "h2_max")] <- "range"
  out[name == "gmax_share" | startsWith(name, "gmax[")] <- "gmax"
  out[startsWith(name, "h2_logratio[")] <- "logratio"
  out[startsWith(name, "VA_logratio[") | startsWith(name, "CVA_prop[")] <-
    "va_logratio"
  out[startsWith(name, "h2_total_logratio[")] <- "total"
  out[startsWith(name, "prop_")] <- "other"
  out[startsWith(name, "R2_fixed_")] <- "fixed"
  out[startsWith(name, "h2_prop[")] <- "h2_prop"
  out[grepl("^rep_(logratio|prop|coord)\\[", name)] <- "repeatability"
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

# Effective sample size below which compQG() and comp_diagnostics() warn.
ess_threshold <- 400
