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
                          delta = 1e-3, phenotyped = NULL) {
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
  out
}
