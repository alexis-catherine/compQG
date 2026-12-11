# Summaries of genetic parameters.

#' Genetic parameters on the proportion scale
#'
#' Maps ilr-scale covariance matrices to heritabilities and genetic
#' correlations of the proportions themselves.
#'
#' * `"exact"`: `V_A,y = E[J] V_A,z E[J]'`, where `J` is the Jacobian of the
#'   inverse ilr transform and the expectation is over the phenotypic
#'   distribution, by Monte Carlo. `V_P,y` is the variance of the
#'   proportions around their expected value given the fixed effects.
#' * `"delta"`: the Jacobian evaluated at the centre only. Fast, but can be
#'   far off for rare parts or large variances.
#'
#' Both are invariant to the choice of ilr basis.
#'
#' When the model has fixed effects, give `mu` as a matrix with one row per
#' individual. The `"exact"` method then averages over those rows, that is,
#' over the covariate values in the data, and `"delta"` uses their mean.
#' `fixed_variance` decides whether variance explained by the fixed
#' effects counts as phenotypic variance. `"exclude"` (default) gives the
#' conditional heritability, `V_A / (V_A + V_R)`, the usual MCMCglmm
#' convention. `"include"` adds the variance of the fixed-effect
#' predictions across records to the denominator, giving the share of all
#' phenotypic variance in the data that is additive genetic. The two agree
#' when there are no covariates.
#'
#' `"exact"` uses random numbers. Call [set.seed()] first for a result you
#' can reproduce.
#'
#' @param mu Mean on the ilr scale: a vector of length `D-1`, or a matrix
#'   with `D-1` columns and one row per individual.
#' @param VA,VR Additive genetic and residual covariance matrices on the
#'   ilr scale. Add any other random-effect variances to `VR`.
#' @param basis The basis that `mu`, `VA` and `VR` are expressed in.
#' @param method `"exact"` or `"delta"`.
#' @param n_mc Monte Carlo sample size for `"exact"`.
#' @param fixed_variance `"exclude"` or `"include"`; see Details.
#' @return A list with `VA` and `VP` (proportion-scale covariance
#'   matrices), `h2`, `rG`, and `mean` (mean composition).
#' @family composition tools
#' @export
#' @examples
#' tp <- comp_params(c(0.5, 0.3, 0.195, 0.005), var_amount = 1)
#' set.seed(1)
#' comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "exact")$h2
#' comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")$h2
#'
#' # From a fitted model: plug in the posterior means. compQG() does this
#' # for every posterior draw instead, which also gives intervals.
#' \donttest{
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
#' k <- ncol(fit$basis)                       # number of ilr coordinates
#' V <- colMeans(fit$model$VCV)               # k * k genetic, then k * k residual
#' VA <- matrix(V[seq_len(k^2)], k, k)
#' VR <- matrix(V[k^2 + seq_len(k^2)], k, k)
#' mu <- colMeans(fit$model$Sol[, seq_len(k)])  # the k intercepts
#' comp_to_proportion(mu, VA, VR, fit$basis)$h2
#' }
comp_to_proportion <- function(mu, VA, VR, basis,
                                method = c("exact", "delta"), n_mc = 1e5,
                                fixed_variance = c("exclude", "include")) {
  method <- match.arg(method)
  fixed_variance <- match.arg(fixed_variance)
  k <- ncol(basis)
  VP <- VA + VR
  if (method == "delta") {
    centre <- if (is.matrix(mu)) colMeans(mu) else mu
    Ey <- drop(comp_ilr_inv(centre, basis))
    J <- ilr_jacobian(Ey, basis)
    EJ <- J
    VAy <- J %*% VA %*% t(J)
    VF <- if (fixed_variance == "include") fixed_effect_cov(mu, k) else 0
    VPy <- J %*% (VP + VF) %*% t(J)
  } else {
    # Expected ilr value of each simulated individual: the single mean, or
    # rows drawn at random from the matrix of fixed-effect predictions.
    M <- if (is.matrix(mu)) {
      mu[sample.int(nrow(mu), n_mc, replace = TRUE), , drop = FALSE]
    } else {
      matrix(mu, n_mc, k, byrow = TRUE)
    }
    # Two independent phenotypes for each simulated individual. Half the
    # mean squared difference within a pair estimates the variance around
    # the individual's expected value, free of fixed-effect variance.
    Y1 <- comp_ilr_inv(M + MASS::mvrnorm(n_mc, rep(0, k), VP), basis)
    Y2 <- comp_ilr_inv(M + MASS::mvrnorm(n_mc, rep(0, k), VP), basis)
    Ey <- (colMeans(Y1) + colMeans(Y2)) / 2
    # E[J] = (diag(E[y]) - E[y y']) Psi
    Eyy <- (crossprod(Y1) + crossprod(Y2)) / (2 * n_mc)
    EJ <- (diag(Ey) - Eyy) %*% basis
    VAy <- EJ %*% VA %*% t(EJ)
    VPy <- if (fixed_variance == "exclude") {
      crossprod(Y1 - Y2) / (2 * n_mc)   # within-record variance only
    } else {
      cov(rbind(Y1, Y2))                # everything, fixed effects included
    }
  }
  parts <- rownames(basis)
  dimnames(VAy) <- dimnames(VPy) <- list(parts, parts)
  list(VA = VAy, VP = VPy, h2 = diag(VAy) / diag(VPy), rG = cov2cor(VAy),
       mean = Ey, J = EJ)
}

# All summaries for one set of parameters, as a named numeric vector.
# `V` is a named list of ilr-scale covariance matrices, one per
# variance component, with the additive genetic one called "animal".
# `gmax_ref` fixes the arbitrary sign of the leading eigenvector.
comp_summaries <- function(mu, V, basis, prop_method = "exact",
                           n_mc = 5000, gmax_ref = NULL,
                           fixed_variance = "exclude", coords = FALSE,
                           logratios = NULL, fixed_share = FALSE,
                           traits = NULL, observed = NULL) {
  D <- nrow(basis)
  k <- ncol(basis)
  # With outside traits, V and mu cover the k ilr coordinates and then the
  # traits. The compositional summaries use the coordinate block only.
  if (length(traits)) {
    V_full <- V
    mu_full <- mu
    V <- lapply(V, function(M) M[seq_len(k), seq_len(k), drop = FALSE])
    mu <- if (is.matrix(mu)) mu[, seq_len(k), drop = FALSE] else mu[seq_len(k)]
  }
  parts <- rownames(basis)
  if (is.null(parts)) parts <- paste0("p", seq_len(D))
  VA <- V$animal
  VP <- Reduce(`+`, V)               # sum of all components
  pr <- pair_index(D)
  pair_lab <- paste0(parts[pr[, 1]], "/", parts[pr[, 2]])
  # Share of each log-ratio's variance explained by the covariates
  # (a marginal R2). Including fixed-effect variance in V_P would lower each
  # log-ratio heritability by exactly this fraction.
  r2_fixed <- NULL
  if (fixed_share || fixed_variance == "include") {
    VF <- fixed_effect_cov(mu, ncol(basis))
    if (fixed_share) {
      TF <- variation_matrix(VF, basis)[pr]
      r2_fixed <- TF / (TF + variation_matrix(VP, basis)[pr])
      names(r2_fixed) <- paste0("R2_fixed_logratio[", pair_lab, "]")
    }
    if (fixed_variance == "include") VP <- VP + VF
  }

  # Heritability of each pairwise log-ratio log(y_i / y_j)
  TP <- variation_matrix(VP, basis)[pr]
  h2_lr <- variation_matrix(VA, basis)[pr] / TP
  names(h2_lr) <- paste0("h2_logratio[", pair_lab, "]")

  # Share of each log-ratio's variance due to each extra random effect
  other <- setdiff(names(V), c("animal", "units"))
  prop_other <- unlist(lapply(other, function(nm) {
    x <- variation_matrix(V[[nm]], basis)[pr] / TP
    names(x) <- paste0("prop_", nm, "_logratio[", pair_lab, "]")
    x
  }))

  # Total heritability with a maternal genetic effect (Willham 1972):
  # (V_A + 1.5 C_AM + 0.5 V_M) / V_P, with C_AM = 0 as fitted.
  h2_total <- NULL
  if (!is.null(V$maternal)) {
    h2_total <- (variation_matrix(VA, basis)[pr] +
                   0.5 * variation_matrix(V$maternal, basis)[pr]) / TP
    names(h2_total) <- paste0("h2_total_logratio[", pair_lab, "]")
  }

  # Range of heritability over all log-contrasts: eigenvalues of VP^-1 VA
  ev <- Re(eigen(solve(VP, VA), only.values = TRUE)$values)

  # Leading genetic direction (g_max), expressed as clr loadings
  eg <- eigen(VA, symmetric = TRUE)
  gmax <- drop(basis %*% eg$vectors[, 1])
  if (!is.null(gmax_ref) && sum(gmax * gmax_ref) < 0) gmax <- -gmax
  names(gmax) <- paste0("gmax[", parts, "]")

  # Pass only the random-effect variance; comp_to_proportion() adds the
  # fixed-effect variance itself when asked to.
  VR_all <- Reduce(`+`, V) - VA
  bt <- comp_to_proportion(mu, VA, VR_all, basis, prop_method, n_mc,
                            fixed_variance)
  h2_prop <- bt$h2
  names(h2_prop) <- paste0("h2_prop[", parts, "]")
  # Evolvability. A log-ratio is on the log scale, so its additive genetic
  # variance is already mean-standardised (Houle 1992). For proportions,
  # the coefficient of additive genetic variation, 100 sqrt(V_A) / mean.
  va_lr <- stats::setNames(variation_matrix(VA, basis)[pr],
                           paste0("VA_logratio[", pair_lab, "]"))
  cva_prop <- stats::setNames(100 * sqrt(diag(bt$VA)) / bt$mean,
                              paste0("CVA_prop[", parts, "]"))
  rG_prop <- bt$rG[pr]
  names(rG_prop) <- paste0("rG_prop[", pair_lab, "]")

  # Repeatability with repeated records: the share of variance that stays
  # with the individual across its records (genetic, permanent environment
  # and, if fitted, maternal).
  rep_out <- NULL
  if ("permanent" %in% names(V)) {
    ind_terms <- intersect(c("animal", "permanent", "maternal"), names(V))
    V_ind <- Reduce(`+`, V[ind_terms])
    rep_lr <- variation_matrix(V_ind, basis)[pr] / TP
    names(rep_lr) <- paste0("rep_logratio[", pair_lab, "]")
    bt_ind <- comp_to_proportion(mu, V_ind, Reduce(`+`, V) - V_ind, basis,
                                  prop_method, n_mc, fixed_variance)
    rep_prop <- stats::setNames(bt_ind$h2, paste0("rep_prop[", parts, "]"))
    rep_coord <- if (coords) {
      x <- diag(V_ind) / diag(VP)
      lab <- attr(basis, "contrasts")
      if (is.null(lab)) lab <- contrast_labels(basis)
      stats::setNames(x, paste0("rep_coord[", lab, "]"))
    }
    rep_out <- c(rep_lr, rep_prop, rep_coord)
  }

  c(h2_min = min(ev), h2_max = max(ev),
    gmax_share = eg$values[1] / sum(eg$values),
    h2_lr, h2_total, va_lr, prop_other, r2_fixed, gmax, h2_prop, cva_prop,
    rG_prop, rep_out,
    if (coords) coord_summaries(VA, VP, basis),
    if (!is.null(logratios)) logratio_summaries(VA, VP, basis, logratios,
                                                skip_h2 = names(h2_lr)),
    if (length(traits)) trait_summaries(V_full, mu_full, basis, traits, bt,
                                        logratios, fixed_variance),
    if (length(observed)) observed_summaries(V_full, mu_full, k, traits,
                                             observed, fixed_variance))
}

# Summaries for outside traits modelled jointly with the composition.
# `V` and `mu` cover the k ilr coordinates, then the traits;
# `bt` is the composition's proportion-scale back-transformation, whose
# mean Jacobian E[J] maps genetic covariances with the coordinates to
# genetic covariances with the proportions.
trait_summaries <- function(V, mu, basis, traits, bt, logratios = NULL,
                            fixed_variance = "exclude") {
  k <- ncol(basis)
  D <- nrow(basis)
  m <- k + length(traits)
  parts <- rownames(basis)
  if (is.null(parts)) parts <- paste0("p", seq_len(D))
  iz <- seq_len(k)
  VA <- V$animal
  VP <- Reduce(`+`, V)
  if (fixed_variance == "include") VP <- VP + fixed_effect_cov(mu, m)
  VAz <- VA[iz, iz, drop = FALSE]

  # Log-ratios: every pair, plus any the user named, as weights on the
  # ilr coordinates (clr weights c become B'c).
  pr <- pair_index(D)
  C <- matrix(0, D, nrow(pr))
  C[cbind(pr[, 1], seq_len(nrow(pr)))] <- 1
  C[cbind(pr[, 2], seq_len(nrow(pr)))] <- -1
  colnames(C) <- paste0(parts[pr[, 1]], "/", parts[pr[, 2]])
  if (!is.null(logratios)) {
    extra <- logratios[, !colnames(logratios) %in% colnames(C), drop = FALSE]
    C <- cbind(C, extra)
  }
  W <- crossprod(basis, C)
  var_lr <- colSums(W * (VAz %*% W))

  out <- lapply(seq_along(traits), function(j) {
    x <- traits[j]
    ix <- k + j
    VAx <- VA[ix, ix]
    g <- VA[iz, ix]                       # genetic covariances with z
    h2 <- VAx / VP[ix, ix]
    r2 <- drop(crossprod(g, solve(VAz, g))) / VAx
    cov_prop <- drop(bt$J %*% g)
    rg_prop <- cov_prop / sqrt(diag(bt$VA) * VAx)
    rg_lr <- drop(crossprod(W, g)) / sqrt(var_lr * VAx)
    c(stats::setNames(h2, paste0("h2_trait[", x, "]")),
      stats::setNames(r2, paste0("R2_genetic[", x, "]")),
      stats::setNames(rg_prop, paste0("rG_prop_trait[", x, " ~ ", parts, "]")),
      stats::setNames(rg_lr, paste0("rG_logratio_trait[", x, " ~ ",
                                    colnames(C), "]")))
  })
  between <- NULL
  if (length(traits) > 1) {
    it <- k + seq_along(traits)
    R <- stats::cov2cor(VA[it, it, drop = FALSE])
    tp <- pair_index(length(traits))
    between <- stats::setNames(R[tp], paste0("rG_traits[", traits[tp[, 1]],
                                             " ~ ", traits[tp[, 2]], "]"))
  }
  c(unlist(out), between)
}

# Observed-scale h2 and mean of Poisson and binary traits via QGglmm. For
# probit, var.p leaves out the fixed unit residual, which QGglmm adds.
observed_summaries <- function(V, mu, k, traits, observed, fixed_variance) {
  VP <- Reduce(`+`, V)
  out <- lapply(names(observed), function(x) {
    ix <- k + match(x, traits)
    var_p <- VP[ix, ix]
    if (observed[[x]] == "binom1.probit") var_p <- var_p - V$units[ix, ix]
    mu_x <- if (is.matrix(mu)) mu[, ix] else mu[ix]
    q <- if (fixed_variance == "include" && length(mu_x) > 1) {
      QGglmm::QGparams(predict = mu_x, var.a = V$animal[ix, ix],
                       var.p = var_p, model = observed[[x]], verbose = FALSE)
    } else {
      QGglmm::QGparams(mu = mean(mu_x), var.a = V$animal[ix, ix],
                       var.p = var_p, model = observed[[x]], verbose = FALSE)
    }
    stats::setNames(c(q$h2.obs, q$mean.obs),
                    paste0(c("h2_obs_trait[", "mean_obs_trait["), x, "]"))
  })
  unlist(out)
}

#' Posterior distribution of compositional genetic summaries
#'
#' Computes every summary reported by [compQG()] for each posterior draw of
#' a [fit_comp_animal()] model. The rows are listed under Value in
#' [compQG()] and explained in `vignette("reading-output")`.
#'
#' The phenotypic variance is the sum of the variance components. With
#' covariates, the proportion-scale summaries average over the records'
#' fixed-effect predictions. Only `coords` summaries depend on the basis.
#'
#' @param fit A `comp_animal` object.
#' @param prop_method Back-transformation to the proportion scale:
#'   `"exact"` (Monte Carlo) or `"delta"` (first order; poor for rare
#'   parts).
#' @param n_draws Number of evenly spaced posterior draws to use. Default:
#'   all.
#' @param n_mc Monte Carlo draws per posterior draw for `"exact"`.
#' @param fixed_variance `"exclude"` for heritabilities conditional on the
#'   fixed effects, or `"include"` to count fixed-effect variance in the
#'   phenotypic variance. With covariates, `R2_fixed_logratio[a/b]` gives
#'   the share either way (Nakagawa and Schielzeth 2013).
#' @param coords If `TRUE`, add the heritability of each ilr coordinate,
#'   `h2_coord[...]`, and their genetic correlations, `rG_coord[...]`.
#'   These depend on the basis; use a basis from [comp_sbp_basis()].
#' @param logratios Log-ratios to add, such as `c("fat/water",
#'   "fat+prot/lcts")`, where `+` takes a geometric mean. Adds their
#'   heritabilities and pairwise genetic correlations, `rG_logratio[...]`.
#' @param observed If `TRUE`, add Poisson and binary threshold traits on
#'   the observed scale with QGglmm (de Villemereuil et al. 2016):
#'   `h2_obs_trait[x]` and `mean_obs_trait[x]`.
#' @param ages For random regression fits, the ages at which to report
#'   every summary. Default: each distinct age if there are at most eight,
#'   otherwise six evenly spaced ages.
#' @param seed Random seed. With `NULL`, one is drawn and stored in the
#'   result as `seed`. The session's random numbers are not changed.
#' @param cores Number of forked processes for the loop over draws (one on
#'   Windows). Results do not depend on it.
#' @references
#' de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
#' methods for evolutionary quantitative genetic inference from generalized
#' mixed models. Genetics 204:1281-1294. \doi{10.1534/genetics.115.186536}
#'
#' Nakagawa S, Schielzeth H (2013). A general and simple method for
#' obtaining R2 from generalized linear mixed-effects models. Methods in
#' Ecology and Evolution 4:133-142. \doi{10.1111/j.2041-210x.2012.00261.x}
#' @return A [coda::mcmc] object with one row per posterior draw used and
#'   one column per summary, named as in [compQG()]. The seed is in
#'   `attr(x, "seed")`; `prop_method`, `fixed_variance` and, for random
#'   regression, `ages` are attributes too.
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
#' post <- comp_posterior(fit, prop_method = "delta", seed = 1)
#' dim(post)
#' # Posterior probability that log(p1/p2) is more heritable than log(p3/p4)
#' mean(post[, "h2_logratio[p1/p2]"] > post[, "h2_logratio[p3/p4]"])
#' @seealso `vignette("reading-output")`, which explains every summary.
#' @family results
#' @export
comp_posterior <- function(fit, prop_method = c("exact", "delta"),
                           n_draws = NULL, n_mc = 5000, seed = NULL,
                           fixed_variance = c("exclude", "include"),
                           coords = FALSE, logratios = NULL,
                           observed = FALSE, ages = NULL,
                           cores = getOption("mc.cores", 1L)) {
  check_fit(fit)
  fixed_share <- length(fit$covariates) > 0
  lr_weights <- if (is.null(logratios)) NULL else
    parse_logratios(logratios, rownames(fit$basis))
  prop_method <- match.arg(prop_method)
  fixed_variance <- match.arg(fixed_variance)
  if (coords && !isTRUE(fit$user_basis)) {
    warning("Coordinates of the default pivot basis depend on the order of ",
            "`parts`; see comp_sbp_basis().", call. = FALSE)
  }
  # Leave the session's random number stream as it was.
  if (is.null(seed)) {
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1))
  }
  withr::local_seed(seed)

  model <- fit$model
  basis <- fit$basis
  k <- ncol(basis)
  traits <- fit$traits
  obs_models <- if (isTRUE(observed)) observed_models(fit) else NULL
  m <- k + length(traits)        # responses: ilr coordinates, then traits
  dims <- fit$dims
  S <- nrow(model$VCV)
  idx <- if (is.null(n_draws)) seq_len(S) else
    unique(round(seq(1, S, length.out = min(n_draws, S))))
  by_groups <- !is.null(fit$by)
  levels_by <- if (by_groups) fit$levels else "all"

  # Posterior mean of every covariance matrix, used for g_max signs.
  V_mean <- fit_covariances(fit, list(VCV = matrix(colMeans(model$VCV), 1)), 1)

  # With covariates or groups the mean differs between records, so we need
  # the fixed-effect prediction for every record. Otherwise every record has
  # the same mean: the k trait intercepts.
  use_predictions <- length(fit$covariates) > 0 || by_groups
  if (use_predictions) X <- fixed_design(model)

  gmax_ref <- lapply(levels_by, function(l) {
    VA <- group_covariances(V_mean, l, fit)$animal[seq_len(k), seq_len(k)]
    drop(basis %*% eigen(VA, symmetric = TRUE)$vectors[, 1])
  })
  names(gmax_ref) <- levels_by

  if (!is.null(fit$age)) {
    post <- age_posterior(fit, idx, ages, V_mean, prop_method, n_mc,
                          fixed_variance, coords, lr_weights, fixed_share,
                          cores)
    out <- coda::mcmc(post)
    attr(out, "seed") <- seed
    attr(out, "prop_method") <- prop_method
    attr(out, "fixed_variance") <- fixed_variance
    attr(out, "ages") <- attr(post, "ages")
    return(out)
  }

  post <- over_draws(idx, cores, function(s) {
    V <- fit_covariances(fit, model, s)
    mu_all <- if (use_predictions) {
      fixed_predictions(model, X, m, s)
    } else {
      unname(model$Sol[s, seq_len(m)])
    }
    if (!by_groups) {
      return(comp_summaries(mu_all, V, basis, prop_method, n_mc,
                            gmax_ref[[1]], fixed_variance, coords,
                            lr_weights, fixed_share, traits, obs_models))
    }
    # One set of summaries per group, then the genetic correlations of each
    # log-ratio between groups.
    per_group <- lapply(levels_by, function(l) {
      x <- comp_summaries(mu_all[fit$groups == l, , drop = FALSE],
                          group_covariances(V, l, fit), basis, prop_method,
                          n_mc, gmax_ref[[l]], fixed_variance, coords,
                          lr_weights, fixed_share, traits, obs_models)
      names(x) <- paste0(l, ":", names(x))
      x
    })
    c(unlist(per_group), cross_group_rG(V$animal, basis, levels_by, traits))
  })
  out <- coda::mcmc(do.call(rbind, post))
  attr(out, "seed") <- seed
  attr(out, "prop_method") <- prop_method
  attr(out, "fixed_variance") <- fixed_variance
  out
}

# QGglmm model for each outside trait that can be put on the observed
# scale. Gaussian traits need no conversion; ordinal threshold
# traits with more than two categories are left out with a message.
observed_models <- function(fit) {
  if (!requireNamespace("QGglmm", quietly = TRUE)) {
    stop("`observed = TRUE` needs the QGglmm package.", call. = FALSE)
  }
  fam <- stats::setNames(fit$trait_family, fit$traits)
  ncat <- fit$trait_categories
  if (is.null(ncat)) ncat <- stats::setNames(rep(2L, length(fam)), names(fam))
  ordinal <- names(fam)[fam == "threshold" & ncat[names(fam)] > 2]
  if (length(ordinal)) {
    message("Skipping ordinal trait(s) on the observed scale: ",
            paste(ordinal, collapse = ", "))
  }
  keep <- fam %in% c("poisson", "threshold") & !names(fam) %in% ordinal
  if (!any(keep)) {
    if (!length(ordinal)) {
      message("No Poisson or binary threshold traits to convert.")
    }
    return(NULL)
  }
  as.list(ifelse(fam[keep] == "poisson", "Poisson.log", "binom1.probit"))
}

# Covariance matrices for one group of a `by` model: that group's
# block of the trait x group genetic matrix, the shared extra random
# effects, and the group's own residual matrix. Without `by`, returns V.
group_covariances <- function(V, level, fit) {
  if (is.null(fit$by)) return(V)
  m <- ncol(fit$basis) + length(fit$traits)
  g <- match(level, fit$levels)
  block <- (g - 1) * m + seq_len(m)
  shared <- setdiff(names(V), c("animal", paste0("units:", fit$levels)))
  c(list(animal = V$animal[block, block, drop = FALSE]), V[shared],
    list(units = V[[paste0("units:", level)]]))
}

# Genetic correlation of each pairwise log-ratio between every two groups.
# For log(y_i / y_j) the contrast in ilr coordinates is
# w = Psi^T (e_i - e_j); its genetic covariance between groups a and b is
# w' G_ab w. Basis-free, like the other log-ratio summaries.
cross_group_rG <- function(G, basis, levels_by, traits = NULL) {
  k <- ncol(basis)
  m <- k + length(traits)
  D <- nrow(basis)
  parts <- rownames(basis)
  if (is.null(parts)) parts <- paste0("p", seq_len(D))
  pr <- pair_index(D)
  W <- vapply(seq_len(nrow(pr)), function(r) {
    c_clr <- numeric(D); c_clr[pr[r, 1]] <- 1; c_clr[pr[r, 2]] <- -1
    drop(t(basis) %*% c_clr)
  }, numeric(k))
  W <- matrix(W, nrow = k)
  block <- function(g) (g - 1) * m + seq_len(k)
  gp <- pair_index(length(levels_by))
  out <- lapply(seq_len(nrow(gp)), function(r) {
    a <- block(gp[r, 1]); b <- block(gp[r, 2])
    # outside traits: plain genetic correlation between groups
    tr <- vapply(seq_along(traits), function(j) {
      ia <- (gp[r, 1] - 1) * m + k + j
      ib <- (gp[r, 2] - 1) * m + k + j
      G[ia, ib] / sqrt(G[ia, ia] * G[ib, ib])
    }, numeric(1))
    if (length(traits)) {
      names(tr) <- paste0("rG_", levels_by[gp[r, 1]], "_",
                          levels_by[gp[r, 2]], "[", traits, "]")
    }
    cov_ab <- colSums(W * (G[a, b] %*% W))
    var_a <- colSums(W * (G[a, a] %*% W))
    var_b <- colSums(W * (G[b, b] %*% W))
    x <- cov_ab / sqrt(var_a * var_b)
    names(x) <- paste0("rG_", levels_by[gp[r, 1]], "_", levels_by[gp[r, 2]],
                       "[", parts[pr[, 1]], "/", parts[pr[, 2]], "]")
    c(x, tr)
  })
  unlist(out)
}

# Covariance across records of the fixed-effect predictions on the ilr
# scale. Zero when every record has the same mean.
fixed_effect_cov <- function(mu, k) {
  if (!is.matrix(mu) || nrow(mu) < 2) return(matrix(0, k, k))
  M <- sweep(mu, 2, colMeans(mu))
  crossprod(M) / nrow(mu)
}

# Heritability of each ilr coordinate and genetic correlation between each
# pair, named by the contrasts they represent. Only meaningful
# for a basis chosen on purpose.
coord_summaries <- function(VA, VP, basis) {
  lab <- attr(basis, "contrasts")
  if (is.null(lab)) lab <- contrast_labels(basis)
  contrast_summaries(VA, VP, diag(ncol(basis)), lab, "coord")
}

# h2 and pairwise rG of the log-contrasts in the columns of `W`, which holds
# their weights on the ilr coordinates. Rows of h2 whose names
# are in `skip_h2` are left out (they are already reported).
contrast_summaries <- function(VA, VP, W, labels, what, skip_h2 = NULL) {
  GA <- crossprod(W, VA %*% W)
  GP <- crossprod(W, VP %*% W)
  h2 <- diag(GA) / diag(GP)
  names(h2) <- paste0("h2_", what, "[", labels, "]")
  h2 <- h2[!names(h2) %in% skip_h2]
  m <- ncol(W)
  if (m < 2) return(h2)
  pr <- pair_index(m)
  rG <- stats::cov2cor(GA)[pr]
  names(rG) <- paste0("rG_", what, "[", labels[pr[, 1]], " ~ ",
                      labels[pr[, 2]], "]")
  c(h2, rG)
}

# Log-ratios named by the user. The clr weights (a D x m matrix
# with columns summing to zero) are turned into weights on the ilr
# coordinates, since a log-contrast c'clr(y) equals (B'c)'z.
logratio_summaries <- function(VA, VP, basis, weights, skip_h2 = NULL) {
  W <- crossprod(basis, weights)
  contrast_summaries(VA, VP, W, colnames(weights), "logratio", skip_h2)
}

# Parse log-ratios like "fat/water" or "fat+prot / lcts" into clr weights:
# 1/r on each of the r numerator parts, -1/s on each of the s
# denominator parts, so each column is log(g(numerator) / g(denominator)).
parse_logratios <- function(logratios, parts) {
  if (!is.character(logratios) || length(logratios) == 0 || anyNA(logratios)) {
    stop("`logratios` must be a character vector such as ",
         'c("fat/water", "prot/water").', call. = FALSE)
  }
  labels <- gsub("\\s+", "", logratios)
  if (anyDuplicated(labels)) {
    stop("`logratios` has duplicates.", call. = FALSE)
  }
  W <- vapply(labels, function(x) {
    sides <- strsplit(x, "/", fixed = TRUE)[[1]]
    if (length(sides) != 2 || any(sides == "")) {
      stop("Write each log-ratio as \"numerator/denominator\", for example ",
           '"fat/water" or "fat+prot/lcts"; got "', x, '".', call. = FALSE)
    }
    num <- strsplit(sides[1], "+", fixed = TRUE)[[1]]
    den <- strsplit(sides[2], "+", fixed = TRUE)[[1]]
    unknown <- setdiff(c(num, den), parts)
    if (length(unknown)) {
      stop("Unknown part(s) in `logratios`: ",
           paste(unknown, collapse = ", "), ". The parts are ",
           paste(parts, collapse = ", "), ".", call. = FALSE)
    }
    if (length(intersect(num, den)) || anyDuplicated(c(num, den))) {
      stop('Each part may appear only once in a log-ratio; got "', x, '".',
           call. = FALSE)
    }
    w <- stats::setNames(numeric(length(parts)), parts)
    w[num] <- 1 / length(num)
    w[den] <- -1 / length(den)
    w
  }, numeric(length(parts)))
  W <- matrix(W, nrow = length(parts), dimnames = list(parts, labels))
  W
}

# Covariance matrices of draw `s` of a fit, as draw_covariances() gives
# them, but with a "shared" by-model rewritten in the "full" layout: one
# (m * groups) genetic matrix with G0 + G_g on the diagonal blocks and G0
# off the diagonal, so every later step treats both models alike.
fit_covariances <- function(fit, model, s) {
  V <- draw_covariances(model, s, fit$dims, fit$structures)
  if (!identical(fit$by_genetic, "shared")) return(V)
  lv <- fit$levels
  G0 <- V$animal
  m <- nrow(G0)
  G <- kronecker(matrix(1, length(lv), length(lv)), G0)
  for (g in seq_along(lv)) {
    b <- (g - 1) * m + seq_len(m)
    G[b, b] <- G[b, b] + V[[paste0("animal:", lv[g])]]
  }
  V$animal <- G
  V[paste0("animal:", lv)] <- NULL
  V
}

# Posterior summaries of a random regression model at chosen ages.
# The coefficient matrices C (coordinate fastest, then
# polynomial degree) become ilr-scale covariance matrices at age t through
# Psi(t) C Psi(t)', with Psi(t) = phi(t)' (x) I_k.
age_posterior <- function(fit, idx, ages, V_mean, prop_method, n_mc,
                          fixed_variance, coords, lr_weights, fixed_share,
                          cores = 1) {
  info <- fit$age
  model <- fit$model
  basis <- fit$basis
  k <- ncol(basis)
  if (is.null(ages)) {
    seen <- sort(as.numeric(names(info$counts)))
    ages <- if (length(seen) <= 8) seen else
      signif(seq(info$range[1], info$range[2], length.out = 6), 3)
  }
  ages <- sort(unique(ages))
  outside <- ages < info$range[1] | ages > info$range[2]
  if (any(outside)) {
    warning("Ages outside the observed range (", info$range[1], " to ",
            info$range[2], ") are extrapolations: ",
            paste(ages[outside], collapse = ", "), call. = FALSE)
  }
  labels <- paste0(info$column, "=", ages)
  Phi <- legendre_basis(ages, info)                     # ages x (order + 1)

  # Fixed-effect design at each age: every record's own age-curve columns
  # are replaced by the values at that age, so covariates keep their
  # record-level values.
  X <- fixed_design(model)
  n <- nrow(X) / k
  X_age <- lapply(seq_along(ages), function(a) {
    Xa <- X
    for (i in seq_len(k)) for (j in seq_len(info$order)) {
      col <- paste0("traitz", i, ":L", j)
      if (col %in% colnames(Xa)) Xa[(i - 1) * n + seq_len(n), col] <-
          Phi[a, j + 1]
    }
    Xa
  })

  # Each term has its own degree: nrow(V) / k coefficients per coordinate.
  at_age <- function(V, a) {
    out <- V
    for (nm in names(V)) {
      d <- nrow(V[[nm]]) / k
      if (d > 1) {
        Psi <- kronecker(Phi[a, seq_len(d), drop = FALSE], diag(k))
        out[[nm]] <- Psi %*% V[[nm]] %*% t(Psi)
      }
    }
    if (!is.null(info$classes)) {
      cls <- as.character(age_class(ages[a], info$breaks))
      out <- out[!startsWith(names(out), "units:")]
      out$units <- V[[paste0("units:", cls)]]
    }
    out
  }
  gmax_ref <- lapply(seq_along(ages), function(a) {
    drop(basis %*% eigen(at_age(V_mean, a)$animal,
                         symmetric = TRUE)$vectors[, 1])
  })
  pr <- pair_index(nrow(basis))
  parts <- rownames(basis)
  pair_lab <- paste0(parts[pr[, 1]], "/", parts[pr[, 2]])
  Psi_all <- kronecker(Phi[, seq_len(fit$dims[["animal"]] / k),
                           drop = FALSE], diag(k))

  post <- over_draws(idx, cores, function(s) {
    V <- fit_covariances(fit, model, s)
    per_age <- lapply(seq_along(ages), function(a) {
      Va <- at_age(V, a)
      mu <- fixed_predictions(model, X_age[[a]], k, s)
      x <- comp_summaries(mu, Va, basis, prop_method, n_mc, gmax_ref[[a]],
                          fixed_variance, coords, lr_weights, fixed_share)
      names(x) <- paste0(labels[a], ":", names(x))
      x
    })
    G_all <- Psi_all %*% V$animal %*% t(Psi_all)
    c(unlist(per_age),
      if (length(ages) > 1) cross_group_rG(G_all, basis, labels))
  })
  out <- do.call(rbind, post)
  attr(out, "ages") <- stats::setNames(ages, labels)
  out
}

# Apply `f` to every posterior draw index in `idx`, in parallel where
# possible. Each draw runs under its own seed, taken from the
# current random stream, so the result is the same for any `cores`.
over_draws <- function(idx, cores, f) {
  seeds <- sample.int(.Machine$integer.max, length(idx))
  g <- function(i) withr::with_seed(seeds[i], f(idx[i]))
  cores <- max(1, min(length(idx), cores), na.rm = TRUE)
  run_parallel(length(idx), g, cores)
}
