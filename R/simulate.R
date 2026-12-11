# Simulation of pedigrees and compositional phenotypes with known parameters.
# Moved from sim_compGLMM.R sections 4 and 7 (sim_pedigree, true_params,
# make_p0, sim_data). The study drivers (run_rep, run_S3, ...) stay with the
# paper, not the package.

#' Simulate a pedigree
#'
#' Non-overlapping generations with random mating and nested full- and
#' half-sib families: each generation, `n_sires` sires are each mated to
#' `dams_per_sire` dams.
#'
#' @param n_gen Number of generations after the founders.
#' @param n_per_gen Individuals per generation (founders included).
#' @param n_sires Sires used per generation.
#' @param dams_per_sire Dams mated to each sire.
#' @return A data frame with columns `animal`, `dam`, `sire` and `gen`,
#'   ordered so that parents come before offspring. Founders have `NA`
#'   parents.
#' @export
#' @examples
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' head(ped)
simulate_pedigree <- function(n_gen = 4, n_per_gen = 500, n_sires = 50,
                              dams_per_sire = 2) {
  ids <- paste0("g0_", seq_len(n_per_gen))
  ped <- data.frame(animal = ids, dam = NA_character_, sire = NA_character_,
                    gen = 0L, stringsAsFactors = FALSE)
  prev <- data.frame(id = ids, sex = sample(c("M", "F"), n_per_gen, TRUE))
  for (g in seq_len(n_gen)) {
    males <- prev$id[prev$sex == "M"]
    females <- prev$id[prev$sex == "F"]
    if (length(males) < n_sires || length(females) < n_sires * dams_per_sire) {
      stop("Not enough males or females for the requested mating design; ",
           "increase `n_per_gen` or reduce `n_sires`.", call. = FALSE)
    }
    sires <- sample(males, n_sires)
    dams <- sample(females, n_sires * dams_per_sire)
    fam <- data.frame(sire = rep(sires, each = dams_per_sire), dam = dams)
    per_fam <- ceiling(n_per_gen / nrow(fam))
    off <- fam[rep(seq_len(nrow(fam)), each = per_fam), ][seq_len(n_per_gen), ]
    ids <- paste0("g", g, "_", seq_len(n_per_gen))
    ped <- rbind(ped, data.frame(animal = ids, dam = off$dam, sire = off$sire,
                                 gen = g, stringsAsFactors = FALSE))
    prev <- data.frame(id = ids, sex = sample(c("M", "F"), n_per_gen, TRUE))
  }
  rownames(ped) <- NULL
  ped
}

#' True genetic parameters for a simulated composition
#'
#' Parameters are built on a log-amount scale, where "no pleiotropy among
#' parts" has a clear meaning, then mapped to ilr coordinates.
#'
#' @param centre Centre composition (length `D`, sums to 1). Optionally
#'   named; the names become part names.
#' @param h2 Average heritability of the log-amounts.
#' @param var_amount Average phenotypic variance of the log-amounts.
#' @param structure `"indep"`: independent genetic effects on each
#'   log-amount. `"pleio"`: adds one shared genetic factor with loadings of
#'   alternating sign.
#' @param factor_share For `"pleio"`, the share of each part's genetic
#'   variance due to the shared factor.
#' @param hetero If `TRUE`, heritability and variance vary across parts
#'   (linear ramps of +/-50%), so the leading genetic direction is defined.
#'   With `FALSE` and `"indep"`, every log-contrast has the same
#'   heritability.
#' @param basis ilr basis used for the returned coordinates.
#' @return A list of class `comp_params` with `mu` (ilr-scale mean), `VA`
#'   and `VR` (ilr-scale additive genetic and residual covariances),
#'   `basis`, and `centre`.
#' @export
#' @examples
#' tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.15, d = 0.05))
#' tp$VA
comp_params <- function(centre = c(0.45, 0.30, 0.20, 0.05), h2 = 0.3,
                        var_amount = 0.5, structure = c("indep", "pleio"),
                        factor_share = 0.6, hetero = TRUE, basis = NULL) {
  structure <- match.arg(structure)
  centre <- drop(check_composition(matrix(centre, 1,
                                          dimnames = list(NULL, names(centre))),
                                   arg = "centre"))
  D <- length(centre)
  if (is.null(basis)) basis <- comp_ilr_basis(D, parts = names(centre))
  check_basis(basis, D)
  h2v <- if (hetero) h2 * seq(1.5, 0.5, length.out = D) else rep(h2, D)
  vv <- if (hetero) var_amount * seq(0.5, 1.5, length.out = D) else rep(var_amount, D)
  if (any(h2v <= 0 | h2v >= 1)) {
    stop("Part-level heritabilities fall outside (0, 1); lower `h2` ",
         "or set `hetero = FALSE`.", call. = FALSE)
  }
  va <- h2v * vv
  VA_amt <- diag(va, D)
  if (structure == "pleio") {
    lam <- sqrt(factor_share * va) * rep(c(1, -1), length.out = D)
    VA_amt <- diag((1 - factor_share) * va, D) + tcrossprod(lam)
  }
  VR_amt <- diag((1 - h2v) * vv, D)
  out <- list(mu = drop(comp_ilr(matrix(centre, 1), basis)),
              VA = t(basis) %*% VA_amt %*% basis,
              VR = t(basis) %*% VR_amt %*% basis,
              basis = basis, centre = centre, structure = structure)
  class(out) <- "comp_params"
  out
}

#' Simulate compositional phenotypes on a pedigree
#'
#' Draws breeding values and residuals on the ilr scale from `params`,
#' maps them to proportions, and optionally adds multinomial count sampling
#' (with zeros replaced by [replace_zeros()]).
#'
#' @param pedigree Pedigree with columns id, dam, sire (in that order),
#'   parents before offspring, e.g. from [simulate_pedigree()].
#' @param params Output of [comp_params()].
#' @param counts If `NULL`, proportions are observed without error.
#'   Otherwise, the mean sequencing or counting depth; each individual's
#'   depth varies lognormally around it.
#' @param delta Zero replacement value, used only with `counts`.
#' @param VM Optional maternal genetic covariance matrix on the ilr scale,
#'   the same size as `params$VA`. Each record then also carries its dam's
#'   maternal genetic value, as fitted by
#'   `fit_comp_animal(maternal = TRUE)`.
#' @param phenotyped Optional ids of the individuals to return. Default:
#'   everyone in the pedigree.
#' @return A data frame with an `animal` column and one column of
#'   proportions per part. The true breeding values (ilr scale) and
#'   `params` are attached as attributes `"breeding_values"` and `"params"`.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' head(dat)
#' summary(rowSums(dat[-1]))
simulate_comp <- function(pedigree, params = comp_params(), counts = NULL,
                          delta = 1e-3, phenotyped = NULL, VM = NULL) {
  if (!inherits(params, "comp_params")) {
    stop("`params` must come from comp_params().", call. = FALSE)
  }
  ped <- check_pedigree(pedigree)
  k <- length(params$mu)
  a <- MCMCglmm::rbv(ped, params$VA)            # rows in pedigree order
  keep <- if (is.null(phenotyped)) seq_len(nrow(ped)) else
    which(ped$animal %in% phenotyped)
  n <- length(keep)
  e <- MASS::mvrnorm(n, rep(0, k), params$VR)
  Z <- sweep(a[keep, , drop = FALSE] + e, 2, params$mu, "+")
  if (!is.null(VM)) {
    # Maternal genetic values: each record gets its dam's value; records
    # with an unknown dam get an independent draw.
    VM <- as.matrix(VM)
    if (!identical(dim(VM), c(k, k))) {
      stop("`VM` must be a ", k, " x ", k, " matrix on the ilr scale.",
           call. = FALSE)
    }
    am <- MCMCglmm::rbv(ped, VM)
    rownames(am) <- ped$animal
    dam <- ped$dam[keep]
    known <- !is.na(dam) & dam %in% ped$animal
    M <- MASS::mvrnorm(n, rep(0, k), VM)
    M[known, ] <- am[dam[known], , drop = FALSE]
    Z <- Z + M
  }
  Y <- comp_ilr_inv(Z, params$basis)
  if (!is.null(counts)) {
    depth <- pmax(10, round(counts * exp(rnorm(n, 0, 0.3))))
    C <- t(vapply(seq_len(n), function(i) rmultinom(1, depth[i], Y[i, ]),
                  numeric(ncol(Y))))
    colnames(C) <- colnames(Y)
    Y <- suppressMessages(replace_zeros(closure(C), delta))
  }
  colnames(Y) <- names(params$centre)
  out <- data.frame(animal = ped$animal[keep], Y, stringsAsFactors = FALSE)
  rownames(a) <- ped$animal
  attr(out, "breeding_values") <- a
  attr(out, "params") <- params
  if (!is.null(VM)) attr(out, "maternal_values") <- am
  out
}

#' Simulate an outside trait that shares genetics with a composition
#'
#' Adds a trait, such as body mass index, to data from [simulate_comp()].
#' Its genetic value is part composition and part its own: a share
#' `R2_genetic` of its genetic variance comes from the genetic value of one
#' log-ratio of the composition, the rest from genes of its own. The true
#' values of the summaries that [compQG()] reports for the trait are
#' attached, so a fit can be checked against them.
#'
#' For `"poisson"` the trait is a count whose log-mean is the latent value;
#' for `"threshold"` it is 1 when the latent value exceeds the threshold
#' that gives `prevalence`. In both cases `h2` and the truths are on the
#' latent scale, with latent residual variance `var * (1 - h2)`.
#'
#' @param data Output of [simulate_comp()].
#' @param pedigree The pedigree used to simulate `data`.
#' @param name Name of the new column.
#' @param h2 Heritability of the trait (latent scale for non-Gaussian
#'   families).
#' @param R2_genetic Share of the trait's genetic variance explained by the
#'   composition's genetic values, between 0 and 1.
#' @param logratio The log-ratio carrying that shared genetic variance,
#'   such as `"neut/lymph"` (default: the first two parts). Its genetic
#'   correlation with the trait is `sqrt(R2_genetic)`.
#' @param family `"gaussian"`, `"poisson"` or `"threshold"`.
#' @param mean,var Mean and total (latent) variance of the trait.
#' @param prevalence Share of 1s for `"threshold"`.
#' @return `data` with the new column. The true values are in
#'   `attr(x, "trait_truth")`, named as in [compQG()] output. For Poisson
#'   and threshold traits, and when QGglmm is installed, they include the
#'   observed-scale `h2_obs_trait` and `mean_obs_trait`.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' dat <- simulate_trait(dat, ped, name = "bmi", mean = 25, var = 9,
#'                       logratio = "p1/p2")
#' attr(dat, "trait_truth")
simulate_trait <- function(data, pedigree, name = "x", h2 = 0.4,
                           R2_genetic = 0.5, logratio = NULL,
                           family = c("gaussian", "poisson", "threshold"),
                           mean = 0, var = 1, prevalence = 0.3) {
  family <- match.arg(family)
  params <- attr(data, "params")
  bv <- attr(data, "breeding_values")
  if (is.null(params) || is.null(bv)) {
    stop("`data` must come from simulate_comp().", call. = FALSE)
  }
  if (h2 <= 0 || h2 >= 1 || R2_genetic < 0 || R2_genetic > 1) {
    stop("`h2` must be in (0, 1) and `R2_genetic` in [0, 1].", call. = FALSE)
  }
  basis <- params$basis
  parts <- rownames(basis)
  if (is.null(logratio)) logratio <- paste0(parts[1], "/", parts[2])
  w_clr <- parse_logratios(logratio, parts)[, 1]
  w <- drop(crossprod(basis, w_clr))                    # weights on z
  VAz <- params$VA
  VA <- h2 * var
  lr_var <- drop(crossprod(w, VAz %*% w))
  s <- sqrt(R2_genetic * VA / lr_var)                    # scales the log-ratio
  ped <- check_pedigree(pedigree)
  idx <- match(data$animal, rownames(bv))
  a_own <- MCMCglmm::rbv(ped, (1 - R2_genetic) * VA)[match(data$animal,
                                                           ped$animal)]
  a <- s * drop(bv[idx, , drop = FALSE] %*% w) + a_own
  latent <- mean + a + stats::rnorm(nrow(data), 0, sqrt(var - VA))
  data[[name]] <- switch(family,
    gaussian = latent,
    poisson = stats::rpois(nrow(data), exp(latent)),
    threshold = as.integer(latent - mean >
                             stats::qnorm(1 - prevalence, 0, sqrt(var))))

  # True values, named as compQG() names them.
  g <- s * drop(VAz %*% w)                               # Cov_A(z, x)
  bt <- to_proportion_scale(params$mu, params$VA, params$VR, basis,
                            n_mc = 1e5)
  rg_prop <- drop(bt$J %*% g) / sqrt(diag(bt$VA) * VA)
  pr <- pair_index(length(parts))
  C <- matrix(0, length(parts), nrow(pr))
  C[cbind(pr[, 1], seq_len(nrow(pr)))] <- 1
  C[cbind(pr[, 2], seq_len(nrow(pr)))] <- -1
  W <- crossprod(basis, C)
  rg_lr <- drop(crossprod(W, g)) / sqrt(colSums(W * (VAz %*% W)) * VA)
  truth <- c(h2, R2_genetic, rg_prop, rg_lr)
  names(truth) <- c(paste0("h2_trait[", name, "]"),
                    paste0("R2_genetic[", name, "]"),
                    paste0("rG_prop_trait[", name, " ~ ", parts, "]"),
                    paste0("rG_logratio_trait[", name, " ~ ",
                           parts[pr[, 1]], "/", parts[pr[, 2]], "]"))
  # Observed-scale truths, as compQG(observed = TRUE) reports them.
  if (family != "gaussian" && requireNamespace("QGglmm", quietly = TRUE)) {
    q <- if (family == "poisson") {
      QGglmm::QGparams(mu = mean, var.a = VA, var.p = var,
                       model = "Poisson.log", verbose = FALSE)
    } else {
      # Probit scale: residual standard deviation 1.
      se <- sqrt(var - VA)
      thr <- stats::qnorm(1 - prevalence, 0, sqrt(var))
      QGglmm::QGparams(mu = -thr / se, var.a = VA / se^2,
                       var.p = VA / se^2, model = "binom1.probit",
                       verbose = FALSE)
    }
    truth <- c(truth, stats::setNames(
      c(q$h2.obs, q$mean.obs),
      paste0(c("h2_obs_trait[", "mean_obs_trait["), name, "]")))
  }
  attr(data, "trait_truth") <- c(attr(data, "trait_truth"), truth)
  data
}
