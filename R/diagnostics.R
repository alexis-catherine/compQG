#' Convergence diagnostics for a fitted model
#'
#' Runs the usual checks on an MCMC chain in one call and puts a short
#' verdict first: the smallest effective sample size, the largest lag-1
#' autocorrelation and any Heidelberger-Welch failures, each compared with
#' a threshold. The full tables follow: MCMCglmm's summary, effective sample
#' sizes and autocorrelations of the fixed effects (`Sol`) and variance
#' components (`VCV`), and Heidelberger-Welch tests of the variance
#' components.
#'
#' When covariates were scaled (`scale_covariates = TRUE`) or a Gaussian
#' outside trait was rescaled (`traits =`), the fixed effects are also
#' reported back in the original units: slopes per unit of the covariate,
#' and intercepts and slopes of each outside trait in its own units. The
#' ilr coordinates have no original units, so their effects stay on the
#' ilr scale. Effects for Poisson or threshold traits stay on the latent
#' scale; the QGglmm package converts those to the observed scale.
#'
#' Parameters that never change, such as the residual variance of a
#' threshold trait (fixed at 1), are left out of the verdict.
#'
#' @param fit A `comp_animal` fit, or any MCMCglmm model.
#' @param file Optional path prefix, such as `"out/model1"`. Writes the
#'   printed report to `<file>_diagnostics.txt` and trace and density
#'   plots of `Sol` and `VCV` to `<file>_traces.pdf`.
#' @param ess_min Effective sample sizes below this are flagged.
#' @param autocorr_max Lag-1 autocorrelations (between kept draws) above
#'   this are flagged.
#' @return An object of class `comp_diagnostics`: a list with the `verdict`
#'   (a data frame), `ess` and `autocorr` (each a list with `Sol` and
#'   `VCV`), `heidel`, `summary` (MCMCglmm's summary), and `fixed_original`
#'   (the fixed effects in original units, or `NULL`). Printing it shows
#'   the report.
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 3000, burnin = 1000, thin = 2)
#' comp_diagnostics(fit)
#' }
comp_diagnostics <- function(fit, file = NULL, ess_min = 1000,
                             autocorr_max = 0.1) {
  model <- if (inherits(fit, "comp_animal")) fit$model else fit
  if (!inherits(model, "MCMCglmm")) {
    stop("`fit` must come from fit_comp_animal() or MCMCglmm().",
         call. = FALSE)
  }
  chains <- list(Sol = model$Sol, VCV = model$VCV)
  # Columns that never move (fixed variances) have no ESS or autocorrelation.
  moving <- lapply(chains, function(x) apply(as.matrix(x), 2, stats::var) > 0)
  ess <- lapply(chains, coda::effectiveSize)
  ac <- lapply(chains, function(x) coda::autocorr.diag(x, lags = c(0, 1)))
  vcv_moving <- coda::mcmc(as.matrix(model$VCV)[, moving$VCV, drop = FALSE],
                           start = stats::start(model$VCV),
                           thin = coda::thin(model$VCV))
  heidel <- coda::heidel.diag(vcv_moving)

  ess_all <- c(ess$Sol[moving$Sol], ess$VCV[moving$VCV])
  ac1 <- c(ac$Sol[2, moving$Sol], ac$VCV[2, moving$VCV])
  failed <- rownames(heidel)[heidel[, "stest"] %in% 0 | heidel[, "htest"] %in% 0]
  verdict <- data.frame(
    check = c("Smallest effective sample size",
              "Largest lag-1 autocorrelation",
              "Heidelberger-Welch failures (VCV)"),
    value = c(signif(min(ess_all), 3), signif(max(ac1), 3), length(failed)),
    worst = c(names(ess_all)[which.min(ess_all)],
              names(ac1)[which.max(ac1)],
              if (length(failed)) paste(failed, collapse = ", ") else ""),
    threshold = c(paste(">=", ess_min), paste("<=", autocorr_max), "0"),
    status = c(if (min(ess_all) >= ess_min) "ok" else "CHECK",
               if (max(ac1) <= autocorr_max) "ok" else "CHECK",
               if (length(failed) == 0) "ok" else "CHECK"),
    stringsAsFactors = FALSE)

  out <- list(verdict = verdict, n_draws = nrow(model$Sol),
              ess = ess, autocorr = ac, heidel = heidel,
              summary = if (inherits(fit, "comp_animal")) summary(fit) else
                summary(model),
              fixed_original = if (inherits(fit, "comp_animal"))
                fixed_original_units(fit) else NULL)
  class(out) <- "comp_diagnostics"

  if (!is.null(file)) {
    dir <- dirname(file)
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
    txt <- paste0(file, "_diagnostics.txt")
    writeLines(utils::capture.output(print(out)), txt)
    pdf_file <- paste0(file, "_traces.pdf")
    grDevices::pdf(pdf_file)
    # Close the device even if plotting fails.
    tryCatch({
      plot(model$Sol)
      plot(model$VCV)
    }, finally = grDevices::dev.off())
    message("Wrote ", txt, " and ", pdf_file, ".")
  }
  out
}

#' @export
print.comp_diagnostics <- function(x, ...) {
  cat("MCMC diagnostics (", x$n_draws, " kept draws)\n\n", sep = "")
  print.data.frame(x$verdict, row.names = FALSE, right = FALSE)
  if (any(x$verdict$status == "CHECK")) {
    cat("\nSome checks failed: run a longer chain, thin more, or both.\n")
  }
  if (!is.null(x$fixed_original)) {
    cat("\n--- Fixed effects in original units ---\n")
    print.data.frame(x$fixed_original, row.names = FALSE, digits = 4)
  }
  cat("\n--- MCMCglmm summary ---\n")
  print(x$summary)
  cat("\n--- Effective sample sizes: fixed effects (Sol) ---\n")
  print(round(x$ess$Sol, 1))
  cat("\n--- Effective sample sizes: variance components (VCV) ---\n")
  print(round(x$ess$VCV, 1))
  cat("\n--- Autocorrelation: fixed effects (Sol) ---\n")
  print(round(x$autocorr$Sol, 3))
  cat("\n--- Autocorrelation: variance components (VCV) ---\n")
  print(round(x$autocorr$VCV, 3))
  cat("\n--- Heidelberger-Welch tests: variance components (VCV) ---\n")
  print(x$heidel)
  invisible(x)
}

# Fixed effects of a comp_animal fit in original units (internal): undoes
# scale_covariates and the rescaling of Gaussian outside traits, draw by
# draw, and reports posterior means and 95% HPD intervals. NULL when
# nothing was rescaled.
fixed_original_units <- function(fit) {
  cov_sc <- fit$covariate_scaling
  tr_sc <- fit$trait_scaling
  if (!length(cov_sc) && !length(tr_sc)) return(NULL)
  Sol <- as.matrix(fit$model$Sol)
  nm <- colnames(Sol)
  resp <- sub("^trait([^:]+).*$", "\\1", nm)
  rest <- ifelse(grepl(":", nm), sub("^[^:]+:", "", nm), "")
  is_intercept <- rest == "" |
    (!is.null(fit$by) & startsWith(rest, fit$by %||% "\001"))
  out <- Sol
  # Covariates: beta_x = beta_s / sd, intercept = a_s - sum(beta_s * mean / sd)
  for (v in names(cov_sc)) {
    ctr <- cov_sc[[v]]["centre"]
    sc <- cov_sc[[v]]["scale"]
    for (j in which(rest == v)) {
      out[, j] <- Sol[, j] / sc
      for (i in which(is_intercept & resp == resp[j])) {
        out[, i] <- out[, i] - Sol[, j] * ctr / sc
      }
    }
  }
  # Gaussian outside traits: back to the trait's own units.
  for (v in names(tr_sc)) {
    cols <- which(resp == v)
    out[, cols] <- out[, cols] * tr_sc[[v]]["scale"]
    icols <- cols[is_intercept[cols]]
    out[, icols] <- out[, icols] + tr_sc[[v]]["centre"]
  }
  hpd <- coda::HPDinterval(coda::mcmc(out))
  data.frame(effect = nm, mean = colMeans(out), lower = hpd[, "lower"],
             upper = hpd[, "upper"],
             units = ifelse(resp %in% names(tr_sc), "trait units",
                            "ilr scale"),
             row.names = NULL, stringsAsFactors = FALSE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
