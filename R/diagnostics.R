#' Convergence diagnostics for a fitted model
#'
#' Effective sample sizes, lag-1 autocorrelations and Heidelberger-Welch
#' tests of the fixed effects and variance components, with a verdict
#' first. Fixed effects of scaled covariates and Gaussian outside traits
#' are also given in original units. Parameters fixed by the model are
#' left out.
#'
#' @param fit A `comp_animal` fit, or any MCMCglmm model.
#' @param file Optional path prefix, such as `"out/model1"`. Writes the
#'   printed report to `<file>_diagnostics.txt` and trace and density
#'   plots of `Sol` and `VCV` to `<file>_traces.pdf`.
#' @param ess_min Effective sample sizes below this are flagged.
#' @param autocorr_max Lag-1 autocorrelations above this are flagged.
#' @return An object of class `comp_diagnostics`: a list with the `verdict`
#'   (a data frame), `ess` and `autocorr` (each a list with `Sol` and
#'   `VCV`), `heidel`, and `fixed_original`
#'   (the fixed effects in original units, or `NULL`). Printing it shows
#'   the report.
#' @seealso `vignette("priors-convergence")`.
#' @family convergence and prior checks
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
comp_diagnostics <- function(fit, file = NULL, ess_min = 400,
                             autocorr_max = 0.1) {
  model <- if (inherits(fit, "comp_animal")) fit$model else fit
  if (!inherits(model, "MCMCglmm")) {
    stop("`fit` must come from fit_comp_animal() or MCMCglmm().",
         call. = FALSE)
  }
  # A pooled fit from comp_gelman() is split back into its chains, so
  # nothing is computed across the join between two chains.
  lengths <- if (inherits(fit, "comp_animal")) fit$chain_lengths
  chains <- list(Sol = split_chains(model$Sol, lengths),
                 VCV = split_chains(model$VCV, lengths))
  # Columns that never move (fixed variances) have no ESS or autocorrelation.
  moving <- lapply(list(Sol = model$Sol, VCV = model$VCV), function(x)
    apply(as.matrix(x), 2, stats::var) > 0)
  ess <- lapply(chains, coda::effectiveSize)
  ac <- lapply(chains, function(x) coda::autocorr.diag(x, lags = c(0, 1)))
  vcv <- if (coda::is.mcmc.list(chains$VCV)) chains$VCV else
    list(coda::mcmc(as.matrix(model$VCV), start = stats::start(model$VCV),
                    thin = coda::thin(model$VCV)))
  heidel_list <- lapply(vcv, function(x) {
    coda::heidel.diag(coda::mcmc(as.matrix(x)[, moving$VCV, drop = FALSE]))
  })
  # One table: a parameter fails if it fails in any chain.
  heidel <- heidel_list[[1]]
  if (length(heidel_list) > 1) {
    for (h in heidel_list[-1]) {
      heidel[, "stest"] <- pmin(heidel[, "stest"], h[, "stest"])
      heidel[, "htest"] <- pmin(heidel[, "htest"], h[, "htest"])
    }
  }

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
              n_chains = max(1, length(lengths)),
              ess = ess, autocorr = ac, heidel = heidel,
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
  cat("MCMC diagnostics (", x$n_draws, " kept draws",
      if (isTRUE(x$n_chains > 1)) paste0(" from ", x$n_chains, " chains"),
      ")\n\n", sep = "")
  print.data.frame(x$verdict, row.names = FALSE, right = FALSE)
  if (any(x$verdict$status == "CHECK")) {
    cat("\nSome checks failed.\n")
  }
  if (!is.null(x$fixed_original)) {
    cat("\n--- Fixed effects in original units ---\n")
    print.data.frame(x$fixed_original, row.names = FALSE, digits = 4)
  }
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

# Fixed effects of a comp_animal fit in original units: undoes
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
  # Group means in a `by` model are named "<by><level>", as MCMCglmm names
  # them (trait:sex gives "traitz1:sexF"). Match them exactly: a prefix
  # test would also catch a covariate whose name starts with the by name.
  by_means <- if (is.null(fit$by)) character(0) else
    paste0(fit$by, fit$levels)
  is_intercept <- rest == "" | rest %in% by_means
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
