#' Refit a model with changed settings (internal)
#'
#' Uses the inputs stored in a `comp_animal` fit. Progress bars are off,
#' since refits often run in parallel.
#' @noRd
refit <- function(fit, ...) {
  if (!inherits(fit, "comp_animal")) {
    stop("`fit` must come from fit_comp_animal().", call. = FALSE)
  }
  if (is.null(fit$inputs)) {
    stop("This fit does not store its inputs (it was made with an older ",
         "version of compQG). Refit it with fit_comp_animal() first.",
         call. = FALSE)
  }
  args <- utils::modifyList(fit$inputs, list(..., progress = FALSE))
  suppressMessages(do.call(fit_comp_animal, args))
}

# Run `f(i)` for i in seq_len(n), in parallel where possible (internal).
# Forking is not available on Windows, so there it runs one at a time.
run_parallel <- function(n, f, cores) {
  if (cores > 1 && .Platform$OS.type != "windows") {
    out <- parallel::mclapply(seq_len(n), f, mc.cores = cores,
                              mc.set.seed = FALSE)
    failed <- vapply(out, inherits, logical(1), "try-error")
    if (any(failed)) {
      stop("A refit failed: ", conditionMessage(attr(out[[which(failed)[1]]],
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
#' Refits the model with the other prior (`"iw"` if the fit used `"px"`,
#' and the other way round), summarises both with [compQG()], and lists
#' every summary side by side. Summaries that move by more than a quarter
#' of the width of their credible interval are flagged: those are driven
#' noticeably by the prior, so report them with care or run longer chains
#' and gather more data.
#'
#' The refit uses exactly the same data and settings, stored in the fit.
#' It takes as long as the original fit.
#'
#' @param fit A `comp_animal` fit.
#' @param shift_max Flag summaries whose posterior median moves by more than
#'   this fraction of the width of the original credible interval.
#' @param seed Seed for the refit's chain and for the Monte Carlo summaries
#'   of both fits, so the comparison is reproducible.
#' @param ... Passed to [compQG()] for both fits, for example `n_mc`,
#'   `coords` or `logratios`.
#' @return An object of class `comp_prior_sensitivity`: a list with the
#'   comparison table (`table`), the `refit`, and the two [compQG()]
#'   summaries. Printing it shows the flagged summaries first.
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
comp_prior_sensitivity <- function(fit, shift_max = 0.25, seed = 1, ...) {
  if (!inherits(fit, "comp_animal")) {
    stop("`fit` must come from fit_comp_animal().", call. = FALSE)
  }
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
              priors = c(old_prior, new_prior), shift_max = shift_max)
  names(out$summaries) <- out$priors
  class(out) <- "comp_prior_sensitivity"
  out
}

#' @export
print.comp_prior_sensitivity <- function(x, digits = 3, ...) {
  tab <- x$table
  cat("Prior sensitivity: ", x$priors[1], " (fitted) against ", x$priors[2],
      " (refit)\n", sep = "")
  msg <- paste0(sum(tab$flag), " of ", nrow(tab), " summaries move by more ",
                "than ", x$shift_max, " of their ", x$priors[1],
                " credible interval width.")
  cat(strwrap(msg, width = getOption("width", 80)), sep = "\n")
  show <- tab[, c("parameter", x$priors[1], x$priors[2], "shift", "shift_rel")]
  if (any(tab$flag)) {
    cat("\nFlagged (largest moves first):\n")
    f <- show[tab$flag, ]
    print.data.frame(f[order(-abs(f$shift_rel)), ], digits = digits,
                     row.names = FALSE)
  }
  cat("\nAll summaries: see x$table.\n")
  invisible(x)
}

#' Gelman-Rubin convergence check with several chains
#'
#' Runs extra chains of the same model from different random seeds (in
#' parallel where possible), then computes the Gelman-Rubin potential scale
#' reduction factor (PSRF, often called R-hat) for the fixed effects and
#' variance components of the MCMCglmm model, and for every [compQG()]
#' summary. Values near 1 mean the chains agree; above `rhat_max` they do
#' not, and the chains need to be longer.
#'
#' The chains are also pooled into one fit, which you can pass to
#' [compQG()] or [comp_diagnostics()] like any other: more draws give
#' tighter Monte Carlo error.
#'
#' Parallel chains use forked processes, which are not available on
#' Windows; there the chains run one after another.
#'
#' @param fit A `comp_animal` fit. It counts as the first chain.
#' @param chains Total number of chains, including `fit`.
#' @param cores Number of chains to run at once.
#' @param rhat_max PSRF values above this are flagged. 1.1 is the classic
#'   threshold; 1.01 is stricter.
#' @param seed Seed for the extra chains.
#' @return An object of class `comp_gelman`: a list with `psrf` (a data
#'   frame of point estimates and upper confidence limits for every
#'   parameter, by `level`: `"model"` or `"summary"`), the `verdict`, the
#'   `fits` (one per chain), and `pooled`, a fit with every chain's draws.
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
                        cores = min(chains - 1, parallel::detectCores()),
                        rhat_max = 1.1, seed = 1) {
  if (!inherits(fit, "comp_animal")) {
    stop("`fit` must come from fit_comp_animal().", call. = FALSE)
  }
  if (chains < 2) stop("`chains` must be at least 2.", call. = FALSE)
  seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max, chains - 1))
  # with_preserve_seed() leaves the session's random numbers untouched.
  extra <- withr::with_preserve_seed(run_parallel(chains - 1, function(i) {
    set.seed(seeds[i])
    refit(fit)
  }, cores = max(1, cores)))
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

  out <- list(psrf = psrf, verdict = verdict, fits = fits, pooled = pooled,
              chains = chains, rhat_max = rhat_max)
  class(out) <- "comp_gelman"
  out
}

#' @export
print.comp_gelman <- function(x, digits = 3, ...) {
  cat("Gelman-Rubin check with ", x$chains, " chains\n\n", sep = "")
  print.data.frame(x$verdict, row.names = FALSE, right = FALSE)
  if (any(x$psrf$flag)) {
    cat("\nAbove ", x$rhat_max, " (largest first):\n", sep = "")
    f <- x$psrf[x$psrf$flag, c("level", "parameter", "psrf", "upper")]
    print.data.frame(utils::head(f[order(-f$psrf), ], 20), digits = digits,
                     row.names = FALSE)
    cat("\nThe chains disagree: run them longer before using the results.\n")
  } else {
    cat("\nAll chains agree. `x$pooled` holds every chain's draws; pass it",
        "to compQG().\n")
  }
  invisible(x)
}
