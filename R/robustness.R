#' Refit a model with changed settings
#'
#' Uses the inputs stored in a `comp_animal` fit. Progress bars are off,
#' since refits often run in parallel.
#' @noRd
refit <- function(fit, ...) {
  check_fit(fit)
  if (is.null(fit$inputs)) stop("`fit` has no stored inputs.", call. = FALSE)
  args <- utils::modifyList(fit$inputs, list(..., progress = FALSE))
  suppressMessages(do.call(fit_comp_animal, args))
}

# Run `f(i)` for i in seq_len(n), in parallel where possible.
# Forking is not available on Windows, so there it runs one at a time.
run_parallel <- function(n, f, cores) {
  if (cores > 1 && .Platform$OS.type != "windows") {
    out <- parallel::mclapply(seq_len(n), f, mc.cores = cores,
                              mc.set.seed = FALSE)
    failed <- vapply(out, inherits, logical(1), "try-error")
    if (any(failed)) {
      stop("A parallel job failed: ", conditionMessage(attr(out[[which(failed)[1]]],
                                                     "condition")),
           call. = FALSE)
    }
    out
  } else {
    lapply(seq_len(n), f)
  }
}

#' Prior sensitivity: refit with the other prior and compare
#'
#' Refits the model with another prior (`"iw"` if the fit used `"px"`,
#' otherwise `"px"`) and compares every [compQG()] summary. Summaries whose
#' median moves by more than `shift_max` of their interval width are
#' flagged. [comp_prior_check()] compares prior and posterior instead.
#'
#' @param fit A `comp_animal` fit.
#' @param shift_max Flag summaries whose posterior median moves by more than
#'   this fraction of the width of the original credible interval.
#' @param ... Passed to [compQG()] for both fits, for example `n_mc`,
#'   `coords` or `logratios`.
#' @return An object of class `comp_prior_sensitivity`: a list with the
#'   comparison table (`table`), the `refit`, and the two [compQG()]
#'   summaries. Printing it shows the flagged summaries first.
#' @seealso `vignette("priors-convergence")`.
#' @family convergence and prior checks
#' @inheritParams comp_posterior
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
#' comp_prior_sensitivity(fit, n_mc = 200)
#' }
comp_prior_sensitivity <- function(fit, shift_max = 0.25, seed = NULL,
                                   ...) {
  check_fit(fit)
  seed <- pick_seed(seed)
  old_prior <- fit$inputs$prior %||% "px"
  new_prior <- if (old_prior == "px") "iw" else "px"
  other <- withr::with_seed(seed, refit(fit, prior = new_prior))
  a <- compQG(fit, seed = seed, ...)
  b <- compQG(other, seed = seed, ...)
  b <- b[match(a$parameter, b$parameter), ]
  width <- a$upper - a$lower
  shift <- b$estimate - a$estimate
  tab <- data.frame(parameter = a$parameter,
                    a$estimate, a$lower, a$upper,
                    b$estimate, b$lower, b$upper,
                    shift = shift,
                    shift_rel = ifelse(width > 0, shift / width, NA_real_),
                    stringsAsFactors = FALSE)
  names(tab)[2:7] <- c(paste0(old_prior, c("", "_lower", "_upper")),
                       paste0(new_prior, c("", "_lower", "_upper")))
  tab$flag <- !is.na(tab$shift_rel) & abs(tab$shift_rel) > shift_max
  out <- list(table = tab, refit = other, summaries = list(a, b),
              priors = c(old_prior, new_prior), shift_max = shift_max,
              seed = seed)
  names(out$summaries) <- out$priors
  class(out) <- "comp_prior_sensitivity"
  out
}

#' @export
print.comp_prior_sensitivity <- function(x, digits = 3, ...) {
  tab <- x$table
  cat("Prior sensitivity: ", x$priors[1], " (fitted) against ", x$priors[2],
      " (refit)\n", sep = "")
  cat(sum(tab$flag), " of ", nrow(tab), " summaries move by more than ",
      x$shift_max, " of their interval width.\n", sep = "")
  show <- tab[, c("parameter", x$priors[1], x$priors[2], "shift", "shift_rel")]
  if (any(tab$flag)) {
    cat("\nFlagged (largest moves first):\n")
    f <- show[tab$flag, ]
    print.data.frame(f[order(-abs(f$shift_rel)), ], digits = digits,
                     row.names = FALSE)
  }
  cat("\nSeed: ", x$seed, "\n", sep = "")
  invisible(x)
}

#' Gelman-Rubin convergence check with several chains
#'
#' Runs extra chains of the model from dispersed starting values and
#' computes the Gelman-Rubin statistic (R-hat) for the model parameters and
#' every [compQG()] summary (Gelman and Rubin 1992).
#'
#' Each extra chain starts from the first chain's posterior mean
#' covariance matrices, with variances scaled by a random factor between
#' `1 / disperse` and `disperse` and correlations moved halfway toward a
#' random matrix. The chains are pooled into one fit, `pooled`, which
#' [compQG()] and [comp_diagnostics()] accept; they treat each chain
#' separately where it matters. Chains run in forked processes, so one at
#' a time on Windows.
#'
#' @references
#' Gelman A, Rubin DB (1992). Inference from iterative simulation using
#' multiple sequences. Statistical Science 7:457-472.
#' \doi{10.1214/ss/1177011136}
#'
#' @param fit A `comp_animal` fit. It counts as the first chain.
#' @param chains Total number of chains, including `fit`.
#' @param cores Number of chains to run at once. Defaults to the
#'   `mc.cores` option, or 2 if that is not set.
#' @param rhat_max R-hat values above this are flagged.
#' @param disperse Spread of the starting variances of the extra chains.
#' @return An object of class `comp_gelman`: a list with `psrf` (a data
#'   frame of point estimates and upper confidence limits for every
#'   parameter, by `level`: `"model"` or `"summary"`), the `verdict`, the
#'   `fits` (one per chain), and `pooled`, a fit with every chain's draws.
#' @seealso `vignette("priors-convergence")`.
#' @family convergence and prior checks
#' @inheritParams comp_posterior
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
#' g <- comp_gelman(fit, chains = 2, cores = 1)
#' g
#' compQG(g$pooled, n_mc = 200)
#' }
comp_gelman <- function(fit, chains = 4,
                        cores = getOption("mc.cores", 2L),
                        rhat_max = 1.1, seed = NULL, disperse = 5) {
  check_fit(fit)
  if (chains < 2) stop("`chains` must be at least 2.", call. = FALSE)
  seed <- pick_seed(seed)
  seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max, chains - 1))
  starts <- withr::with_seed(seed, lapply(seq_len(chains - 1), function(i)
    dispersed_start(fit, disperse)))
  # with_preserve_seed() leaves the session's random numbers untouched.
  extra <- withr::with_preserve_seed(run_parallel(chains - 1, function(i) {
    set.seed(seeds[i])
    refit(fit, start = starts[[i]])
  }, cores = max(1, min(chains - 1, cores), na.rm = TRUE)))
  fits <- c(list(fit), extra)

  # Model level: Sol and the variance components that move.
  as_list <- function(part) {
    mats <- lapply(fits, function(f) as.matrix(f$model[[part]]))
    keep <- Reduce(`&`, lapply(mats, function(m) apply(m, 2, stats::var) > 0))
    coda::mcmc.list(lapply(mats, function(m) coda::mcmc(m[, keep, drop = FALSE])))
  }
  model_psrf <- do.call(rbind, lapply(c("Sol", "VCV"), function(part) {
    g <- coda::gelman.diag(as_list(part), autoburnin = FALSE,
                           multivariate = FALSE)$psrf
    data.frame(level = "model", parameter = rownames(g), psrf = g[, 1],
               upper = g[, 2], stringsAsFactors = FALSE)
  }))
  # Summary level: the delta method keeps this fast.
  post <- coda::mcmc.list(lapply(fits, function(f) {
    comp_posterior(f, prop_method = "delta", seed = seed)
  }))
  g <- coda::gelman.diag(post, autoburnin = FALSE, multivariate = FALSE)$psrf
  summary_psrf <- data.frame(level = "summary", parameter = rownames(g),
                             psrf = g[, 1], upper = g[, 2],
                             stringsAsFactors = FALSE)
  psrf <- rbind(model_psrf, summary_psrf)
  rownames(psrf) <- NULL
  psrf$flag <- !is.na(psrf$psrf) & psrf$psrf > rhat_max

  verdict <- do.call(rbind, lapply(c("model", "summary"), function(l) {
    p <- psrf[psrf$level == l, ]
    data.frame(level = l, max_psrf = signif(max(p$psrf, na.rm = TRUE), 4),
               worst = p$parameter[which.max(p$psrf)],
               n_above = sum(p$flag), threshold = rhat_max,
               status = if (any(p$flag)) "CHECK" else "ok",
               stringsAsFactors = FALSE)
  }))

  pooled <- fit
  pooled$model$Sol <- coda::mcmc(do.call(rbind, lapply(fits, function(f)
    as.matrix(f$model$Sol))))
  pooled$model$VCV <- coda::mcmc(do.call(rbind, lapply(fits, function(f)
    as.matrix(f$model$VCV))))
  pooled$chains <- chains
  pooled$chain_lengths <- vapply(fits, function(f) nrow(f$model$VCV),
                                 numeric(1))

  out <- list(psrf = psrf, verdict = verdict, fits = fits, pooled = pooled,
              chains = chains, rhat_max = rhat_max, seed = seed)
  class(out) <- "comp_gelman"
  out
}

#' @export
print.comp_gelman <- function(x, digits = 3, ...) {
  cat("Gelman-Rubin check with ", x$chains, " chains (seed ", x$seed,
      ")\n\n", sep = "")
  print.data.frame(x$verdict, row.names = FALSE, right = FALSE)
  if (any(x$psrf$flag)) {
    cat("\nAbove ", x$rhat_max, " (largest first):\n", sep = "")
    f <- x$psrf[x$psrf$flag, c("level", "parameter", "psrf", "upper")]
    print.data.frame(utils::head(f[order(-f$psrf), ], 20), digits = digits,
                     row.names = FALSE)
  } else {
    cat("\nAll chains agree.\n")
  }
  invisible(x)
}

# Starting values for an extra chain: posterior mean G and R matrices with
# variances and correlations perturbed. Fixed blocks keep their values.
dispersed_start <- function(fit, disperse = 5) {
  model <- fit$model
  mean_model <- list(VCV = matrix(colMeans(model$VCV), 1))
  V <- draw_covariances(mean_model, 1, fit$dims, fit$structures)
  is_r <- startsWith(names(V), "units")
  spec <- fit$prior_spec
  r_specs <- if (!is.null(spec$R$V)) list(spec$R) else spec$R
  shake <- function(M, idv = FALSE) {
    d <- nrow(M)
    f <- exp(stats::runif(d, -log(disperse), log(disperse)))
    if (idv) return(matrix(M[1, 1] * f[1], 1, 1))
    sd <- sqrt(diag(M) * f)
    R0 <- stats::cov2cor(MCMCglmm::rIW(diag(d), d + 1, n = 1) |>
                           matrix(d, d))
    C <- 0.5 * stats::cov2cor(M) + 0.5 * R0
    out <- C * outer(sd, sd)
    (out + t(out)) / 2
  }
  G <- lapply(names(V)[!is_r], function(nm)
    shake(V[[nm]], identical(fit$structures[[nm]], "idv")))
  names(G) <- paste0("G", seq_along(G))
  R <- lapply(seq_along(which(is_r)), function(j) {
    M <- shake(V[[which(is_r)[j]]])
    fix <- r_specs[[j]]$fix
    if (!is.null(fix)) M <- fix_block(M, r_specs[[j]]$V, fix)
    M
  })
  names(R) <- paste0("R", seq_along(R))
  list(G = G, R = R)
}

# Rescale a covariance matrix so that its block from index `fix` on equals
# that block of `V`, keeping it positive definite.
fix_block <- function(M, V, fix) {
  d <- nrow(M)
  b <- fix:d
  e <- eigen(M[b, b, drop = FALSE], symmetric = TRUE)
  inv_sqrt <- e$vectors %*% diag(1 / sqrt(e$values), length(b)) %*%
    t(e$vectors)
  ev <- eigen(V[b, b, drop = FALSE], symmetric = TRUE)
  v_sqrt <- ev$vectors %*% diag(sqrt(ev$values), length(b)) %*% t(ev$vectors)
  Tm <- diag(d)
  Tm[b, b] <- v_sqrt %*% inv_sqrt
  out <- Tm %*% M %*% t(Tm)
  out[b, b] <- V[b, b]
  (out + t(out)) / 2
}

# Split the rows of a pooled draws matrix back into its chains.
# Returns an mcmc.list, or a single mcmc object when `lengths` is NULL,
# does not match the number of rows, or gives chains of different lengths
# (which coda's mcmc.list cannot hold).
split_chains <- function(x, lengths = NULL) {
  x <- as.matrix(x)
  if (is.null(lengths) || length(lengths) < 2 || sum(lengths) != nrow(x) ||
      length(unique(lengths)) > 1) {
    return(coda::mcmc(x))
  }
  chain <- rep(seq_along(lengths), lengths)
  coda::mcmc.list(lapply(seq_along(lengths), function(i)
    coda::mcmc(x[chain == i, , drop = FALSE])))
}

# A seed to use: `seed` itself, or one drawn at random without changing the
# session's random number stream.
pick_seed <- function(seed = NULL) {
  if (is.null(seed)) {
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1))
  }
  seed
}
