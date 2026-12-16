#' Compare each summary's prior with its posterior
#'
#' Draws the variance components from the model's prior, computes the
#' [compQG()] summaries from them, and compares each summary's prior and
#' posterior intervals. A posterior nearly as wide as its prior means the
#' data say little about that summary. Fixed effects are held at their
#' posterior means.
#'
#' @param fit A `comp_animal` fit.
#' @param n_draws Number of prior draws.
#' @param width_max Summaries whose 95% posterior interval is wider than
#'   this fraction of their 95% prior interval are flagged.
#' @param ... Passed to [comp_posterior()] for both prior and posterior,
#'   for example `ages`, `coords` or `logratios`. `prop_method` defaults
#'   to `"delta"` here, for speed.
#' @return An object of class `comp_prior_check`: a list with `table` (one
#'   row per summary: prior and posterior medians and 95% intervals, the
#'   ratio of their widths, and a flag), and the `prior` and `posterior`
#'   draws. Print it for the flagged rows, plot it to overlay the two
#'   distributions.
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
#' pc <- comp_prior_check(fit, n_draws = 500)
#' pc
#' plot(pc)
#' }
comp_prior_check <- function(fit, n_draws = 1000, seed = NULL, width_max = 0.5,
                             ...) {
  check_fit(fit)
  if (is.null(fit$prior_spec)) {
    stop("`fit` has no stored prior; refit it.", call. = FALSE)
  }
  seed <- pick_seed(seed)
  args <- list(...)
  if (is.null(args$prop_method)) args$prop_method <- "delta"

  prior_fit <- fit
  vcv <- withr::with_seed(seed, prior_vcv_draws(fit, n_draws))
  colnames(vcv) <- colnames(fit$model$VCV)
  prior_fit$model$VCV <- coda::mcmc(vcv)
  sol <- matrix(colMeans(fit$model$Sol), n_draws, ncol(fit$model$Sol),
                byrow = TRUE, dimnames = list(NULL, colnames(fit$model$Sol)))
  prior_fit$model$Sol <- coda::mcmc(sol)

  prior <- suppressWarnings(do.call(comp_posterior,
                                    c(list(prior_fit, seed = seed), args)))
  post <- do.call(comp_posterior, c(list(fit, seed = seed), args))
  common <- intersect(colnames(post), colnames(prior))
  q <- function(x) apply(as.matrix(x)[, common, drop = FALSE], 2,
                         stats::quantile, c(0.5, 0.025, 0.975), na.rm = TRUE)
  qp <- q(prior)
  qo <- q(post)
  ratio <- (qo[3, ] - qo[2, ]) / (qp[3, ] - qp[2, ])
  table <- data.frame(parameter = common,
                      prior_median = qp[1, ], prior_lower = qp[2, ],
                      prior_upper = qp[3, ],
                      post_median = qo[1, ], post_lower = qo[2, ],
                      post_upper = qo[3, ],
                      width_ratio = ratio,
                      flag = !is.na(ratio) & ratio > width_max,
                      row.names = NULL, stringsAsFactors = FALSE)
  out <- list(table = table, prior = prior, posterior = post,
              width_max = width_max, seed = seed)
  class(out) <- "comp_prior_check"
  out
}

# Draws of every variance component from the fit's prior, in the column
# layout of the fit's VCV.
prior_vcv_draws <- function(fit, n) {
  spec <- fit$prior_spec
  g_specs <- spec$G
  r_specs <- if (!is.null(spec$R$V)) list(spec$R) else spec$R
  is_r <- startsWith(names(fit$dims), "units")
  draw_g <- function(g) {
    d <- nrow(as.matrix(g$V))
    W <- MCMCglmm::rIW(as.matrix(g$V), g$nu, n = n)
    if (is.null(g$alpha.V)) return(W)
    a <- MASS::mvrnorm(n, g$alpha.mu, g$alpha.V)
    a <- matrix(a, n, d)
    # G = diag(a) W diag(a), column-major vec: element (i, j) scales by a_i a_j
    idx <- expand.grid(i = seq_len(d), j = seq_len(d))
    W * a[, idx$i, drop = FALSE] * a[, idx$j, drop = FALSE]
  }
  draw_r <- function(r) {
    if (is.null(r$fix)) {
      MCMCglmm::rIW(as.matrix(r$V), r$nu, n = n)
    } else {
      MCMCglmm::rIW(as.matrix(r$V), r$nu, fix = r$fix, n = n)
    }
  }
  cols <- c(lapply(g_specs, draw_g), lapply(r_specs, draw_r))
  if (length(cols) != length(fit$dims)) {
    stop("The stored prior does not match the model's variance components.",
         call. = FALSE)
  }
  do.call(cbind, cols)
}

#' @export
print.comp_prior_check <- function(x, digits = 3, ...) {
  tab <- x$table
  cat("Prior against posterior: medians and 95% intervals\n")
  cat("width_ratio: posterior over prior interval width; flagged above ",
      x$width_max, ".\n", sep = "")
  n_flag <- sum(tab$flag)
  cat("\n", n_flag, " of ", nrow(tab), " summaries flagged.\n", sep = "")
  show <- if (n_flag) tab[tab$flag, ] else
    tab[order(-tab$width_ratio), ][seq_len(min(10, nrow(tab))), ]
  if (!n_flag) cat("The least informed:\n")
  print.data.frame(show[, setdiff(names(show), "flag")], digits = digits,
                   row.names = FALSE, ...)
  if (!is.null(x$seed)) cat("\nSeed: ", x$seed, "\n", sep = "")
  invisible(x)
}

#' Plot prior against posterior
#'
#' Overlays the prior (grey) and posterior (orange) density of each chosen
#' summary.
#'
#' @param x A `comp_prior_check` from [comp_prior_check()].
#' @param parameters Regular expression choosing the summaries. Default:
#'   log-ratio and trait heritabilities, and maternal shares.
#' @param max_panels At most this many panels.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @family convergence and prior checks
#' @export
plot.comp_prior_check <- function(x, parameters = NULL, max_panels = 12,
                                  ...) {
  if (is.null(parameters)) {
    parameters <- "(^|:)(h2_logratio|h2_trait|prop_maternal_logratio)\\["
  }
  pars <- x$table$parameter[grepl(parameters, x$table$parameter)]
  if (!length(pars)) stop("No summaries match `parameters`.", call. = FALSE)
  pars <- utils::head(pars, max_panels)
  nc <- min(3, length(pars))
  old <- graphics::par(mfrow = c(ceiling(length(pars) / nc), nc),
                       mar = c(3, 3, 2.5, 1), mgp = c(1.8, 0.5, 0), las = 1,
                       tcl = -0.3, oma = c(2, 0, 0, 0))
  on.exit(graphics::par(old), add = TRUE)
  dens <- function(v) {
    v <- v[is.finite(v)]
    rng <- range(v)
    # Heritabilities and shares live in [0, 1], correlations in [-1, 1].
    stats::density(v, from = rng[1], to = rng[2])
  }
  for (i in seq_along(pars)) {
    dp <- dens(as.matrix(x$prior)[, pars[i]])
    do <- dens(as.matrix(x$posterior)[, pars[i]])
    graphics::plot(do, main = "", xlab = "", ylab = "Density", bty = "l",
                   xlim = range(dp$x, do$x),
                   ylim = c(0, max(dp$y, do$y)), type = "n")
    graphics::polygon(c(dp$x, rev(dp$x)), c(dp$y, rep(0, length(dp$y))),
                      col = "grey80", border = NA)
    graphics::polygon(c(do$x, rev(do$x)), c(do$y, rep(0, length(do$y))),
                      col = grDevices::adjustcolor("#D55E00", 0.6),
                      border = NA)
    panel_title(i, pars[i])
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0),
                mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot.new()
  graphics::legend("bottom", legend = c("prior", "posterior"),
                   fill = c("grey80", grDevices::adjustcolor("#D55E00", 0.6)),
                   border = NA, bty = "n", horiz = TRUE, xpd = NA)
  invisible(x)
}
