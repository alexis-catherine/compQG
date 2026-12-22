# Simulation of pedigrees and compositional phenotypes with known parameters.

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
#' @family simulation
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
#' @family simulation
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
#' (with zeros replaced by [comp_replace_zeros()]).
#'
#' Besides the basic design (one record per individual), this can simulate
#' the designs that [fit_comp_animal()] fits, with known answers for
#' recovery and power studies:
#'
#' * repeated records (`n_records`), with a permanent-environment effect
#'   (`VPE`), for `fit_comp_animal(repeated = TRUE)`;
#' * random regression on age (`ages`, `VA_slope`), for
#'   `fit_comp_animal(age = "age", age_order = 1, repeated = TRUE)`;
#' * groups such as the sexes (`groups`, `rG_groups`), for
#'   `fit_comp_animal(by = "group")`;
#' * maternal genetic effects (`VM`), for `fit_comp_animal(maternal =
#'   TRUE)`.
#'
#' The true values of the summaries that [compQG()] reports for these
#' designs, named as it names them, are attached as `attr(x, "truth")`
#' where they are simple to state: per-age `VA_logratio` and
#' `h2_logratio` for random regression, and the cross-group genetic
#' correlation of each log-ratio for groups.
#'
#' @param pedigree Pedigree with columns id, dam, sire (in that order),
#'   parents before offspring, e.g. from [simulate_pedigree()].
#' @param params Output of [comp_params()]. With `groups`, ignored.
#' @param counts If `NULL`, proportions are observed without error.
#'   Otherwise, the mean sequencing or counting depth; each record's
#'   depth varies lognormally around it.
#' @param delta Zero replacement value, used only with `counts`.
#' @param phenotyped Optional ids of the individuals to return. Default:
#'   everyone in the pedigree.
#' @param VM Optional maternal genetic covariance matrix on the ilr scale,
#'   the same size as `params$VA`. Each record then also carries its dam's
#'   maternal genetic value, as fitted by
#'   `fit_comp_animal(maternal = TRUE)`.
#' @param n_records Number of records per individual.
#' @param VPE With `n_records > 1`, an optional permanent-environment
#'   covariance matrix on the ilr scale, shared by all records of an
#'   individual. `params$VR` is then the variance between records of the
#'   same individual.
#' @param ages Optional ages of the records, one per record (length
#'   `n_records`); returned in an `age` column. With `VA_slope`, the
#'   genetic values change linearly with age.
#' @param VA_slope With `ages`, the covariance matrix (ilr scale) of the
#'   genetic slopes on age. Genetic values follow `a0 + phi1(t) a1`, where
#'   `phi1` is the normalised first-degree Legendre polynomial of age over
#'   the range of `ages` (as `fit_comp_animal(age = )` uses), `a0` has
#'   covariance `params$VA` and `a1` covariance `VA_slope`, independent of
#'   `a0`. `params$VA` is then the genetic variance at the middle of the
#'   age range.
#' @param groups Optional named list of [comp_params()] objects, one per
#'   group (such as `list(F = pF, M = pM)`), with the same parts and
#'   basis. Each individual is assigned a group at random, returned in a
#'   `group` column, and gets that group's mean, genetic and residual
#'   matrices.
#' @param rG_groups With `groups`, the genetic correlation between groups:
#'   the genetic values of groups `i` and `j` have covariance
#'   `rG_groups * S_i S_j'`, where `S` is the symmetric square root of
#'   each group's `VA`. With equal matrices, every log-ratio then has
#'   cross-group genetic correlation `rG_groups`.
#' @return A data frame with an `animal` column (plus `record`, `age` or
#'   `group` columns where used) and one column of proportions per part.
#'   The true breeding values (ilr scale) and `params` are attached as
#'   attributes `"breeding_values"` and `"params"`.
#' @seealso `vignette("repeated-measures")` and `vignette("model-extensions")` for simulated designs.
#' @family simulation
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' head(dat)
#' summary(rowSums(dat[-1]))
#'
#' # Three records per individual at ages 1, 2 and 3, with genetic slopes
#' tp <- comp_params()
#' long <- simulate_comp(ped, tp, n_records = 3, VPE = 0.2 * tp$VR,
#'                       ages = 1:3, VA_slope = 0.5 * tp$VA)
#' head(long)
#' head(attr(long, "truth"))
simulate_comp <- function(pedigree, params = comp_params(), counts = NULL,
                          delta = 1e-3, phenotyped = NULL, VM = NULL,
                          n_records = 1, VPE = NULL, ages = NULL,
                          VA_slope = NULL, groups = NULL, rG_groups = 1) {
  if (!is.null(groups)) {
    if (!is.list(groups) || length(groups) < 2 || is.null(names(groups)) ||
        !all(vapply(groups, inherits, logical(1), "comp_params"))) {
      stop("`groups` must be a named list of at least two comp_params() ",
           "objects.", call. = FALSE)
    }
    same <- vapply(groups, function(g)
      isTRUE(all.equal(g$basis, groups[[1]]$basis)), logical(1))
    if (!all(same)) {
      stop("Every group in `groups` must use the same parts and basis.",
           call. = FALSE)
    }
    if (!is.numeric(rG_groups) || length(rG_groups) != 1 ||
        abs(rG_groups) > 1) {
      stop("`rG_groups` must be a single number between -1 and 1.",
           call. = FALSE)
    }
    if (!is.null(ages)) {
      stop("`groups` cannot yet be combined with `ages`, as in ",
           "fit_comp_animal().", call. = FALSE)
    }
    params <- groups[[1]]
  }
  if (!inherits(params, "comp_params")) {
    stop("`params` must come from comp_params().", call. = FALSE)
  }
  if (length(n_records) != 1 || n_records < 1 || n_records != round(n_records)) {
    stop("`n_records` must be a whole number, at least 1.", call. = FALSE)
  }
  if (!is.null(VPE) && n_records < 2) {
    stop("`VPE` needs `n_records` of at least 2.", call. = FALSE)
  }
  if (!is.null(ages) && length(ages) != n_records) {
    stop("`ages` must give one age per record (`n_records` values).",
         call. = FALSE)
  }
  if (!is.null(VA_slope) && is.null(ages)) {
    stop("`VA_slope` needs `ages`.", call. = FALSE)
  }
  ped <- check_pedigree(pedigree)
  k <- length(params$mu)
  check_square <- function(M, what) {
    M <- as.matrix(M)
    if (!identical(dim(M), c(k, k))) {
      stop("`", what, "` must be a ", k, " x ", k, " matrix on the ilr scale.",
           call. = FALSE)
    }
    M
  }
  keep <- if (is.null(phenotyped)) seq_len(nrow(ped)) else
    which(ped$animal %in% phenotyped)
  n <- length(keep)

  # Genetic values of each phenotyped individual: one k-vector (basic),
  # intercept and slope (ages), or one k-vector per group (groups).
  group <- NULL
  if (!is.null(groups)) {
    G <- length(groups)
    roots <- lapply(groups, function(g) {
      e <- eigen(g$VA, symmetric = TRUE)
      e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
    })
    G_full <- matrix(0, k * G, k * G)
    for (i in seq_len(G)) for (j in seq_len(G)) {
      bi <- (i - 1) * k + seq_len(k)
      bj <- (j - 1) * k + seq_len(k)
      G_full[bi, bj] <- if (i == j) groups[[i]]$VA else
        rG_groups * roots[[i]] %*% t(roots[[j]])
    }
    a <- MCMCglmm::rbv(ped, G_full)
    group <- sample(names(groups), n, replace = TRUE)
    gi <- match(group, names(groups))
    a_own <- t(vapply(seq_len(n), function(r)
      a[keep[r], (gi[r] - 1) * k + seq_len(k)], numeric(k)))
    mu <- t(vapply(groups, function(g) g$mu, numeric(k)))[gi, , drop = FALSE]
  } else if (!is.null(VA_slope)) {
    VA_slope <- check_square(VA_slope, "VA_slope")
    K <- rbind(cbind(params$VA, matrix(0, k, k)),
               cbind(matrix(0, k, k), VA_slope))
    a <- MCMCglmm::rbv(ped, K)
    a_own <- a[keep, , drop = FALSE]
    mu <- matrix(params$mu, n, k, byrow = TRUE)
  } else {
    a <- MCMCglmm::rbv(ped, params$VA)            # rows in pedigree order
    a_own <- a[keep, , drop = FALSE]
    mu <- matrix(params$mu, n, k, byrow = TRUE)
  }

  # Maternal genetic values: each individual gets its dam's value; those
  # with an unknown dam get an independent draw.
  M <- matrix(0, n, k)
  am <- NULL
  if (!is.null(VM)) {
    VM <- check_square(VM, "VM")
    am <- MCMCglmm::rbv(ped, VM)
    rownames(am) <- ped$animal
    dam <- ped$dam[keep]
    known <- !is.na(dam) & dam %in% ped$animal
    M <- MASS::mvrnorm(n, rep(0, k), VM)
    M[known, ] <- am[dam[known], , drop = FALSE]
  }
  pe <- if (is.null(VPE)) matrix(0, n, k) else
    MASS::mvrnorm(n, rep(0, k), check_square(VPE, "VPE"))

  # Records: one block of n rows per record number.
  rec <- rep(seq_len(n_records), each = n)
  ind <- rep(seq_len(n), times = n_records)
  N <- length(rec)
  genetic <- a_own[ind, seq_len(k), drop = FALSE]
  phi <- NULL
  if (!is.null(ages)) {
    age_rec <- ages[rec]
    info <- list(order = 1, range = range(ages))
    phi <- legendre_basis(age_rec, info)[, 2]
    if (!is.null(VA_slope)) {
      genetic <- genetic + phi * a_own[ind, k + seq_len(k), drop = FALSE]
    }
  }
  E <- if (is.null(groups)) {
    MASS::mvrnorm(N, rep(0, k), params$VR)
  } else {
    E <- matrix(0, N, k)
    for (g in names(groups)) {
      rows <- which(group[ind] == g)
      if (length(rows)) {
        E[rows, ] <- MASS::mvrnorm(length(rows), rep(0, k), groups[[g]]$VR)
      }
    }
    E
  }
  E <- matrix(E, N, k)
  Z <- mu[ind, , drop = FALSE] + genetic + M[ind, , drop = FALSE] +
    pe[ind, , drop = FALSE] + E
  Y <- comp_ilr_inv(Z, params$basis)
  if (!is.null(counts)) {
    depth <- pmax(10, round(counts * exp(rnorm(N, 0, 0.3))))
    C <- t(vapply(seq_len(N), function(i) rmultinom(1, depth[i], Y[i, ]),
                  numeric(ncol(Y))))
    colnames(C) <- colnames(Y)
    Y <- suppressMessages(comp_replace_zeros(closure(C), delta))
  }
  dimnames(Y) <- list(NULL, names(params$centre))
  out <- data.frame(animal = ped$animal[keep][ind], stringsAsFactors = FALSE)
  if (n_records > 1) out$record <- rec
  if (!is.null(ages)) out$age <- ages[rec]
  if (!is.null(groups)) out$group <- group[ind]
  out <- cbind(out, as.data.frame(Y))
  rownames(a) <- ped$animal
  attr(out, "breeding_values") <- a
  attr(out, "params") <- params
  if (!is.null(VM)) attr(out, "maternal_values") <- am
  design <- c(if (n_records > 1) "repeated", if (!is.null(VA_slope)) "age",
              if (!is.null(groups)) "groups", if (!is.null(VM)) "maternal")
  attr(out, "design") <- if (length(design)) design else "basic"

  # True values of the summaries compQG() reports for these designs.
  basis <- params$basis
  pr <- pair_index(nrow(basis))
  lab <- paste0(rownames(basis)[pr[, 1]], "/", rownames(basis)[pr[, 2]])
  truth <- NULL
  if (!is.null(VA_slope)) {
    VR_other <- params$VR + (if (is.null(VPE)) 0 else VPE) +
      (if (is.null(VM)) 0 else VM)
    u <- sort(unique(ages))
    phis <- legendre_basis(u, list(order = 1, range = range(ages)))[, 2]
    truth <- unlist(lapply(seq_along(u), function(i) {
      VA_t <- params$VA + phis[i]^2 * VA_slope
      va <- variation_matrix(VA_t, basis)[pr]
      vp <- variation_matrix(VA_t + VR_other, basis)[pr]
      stats::setNames(c(va, va / vp),
                      paste0("age=", u[i], ":",
                             rep(c("VA_logratio[", "h2_logratio["),
                                 each = length(lab)), lab, "]"))
    }))
  }
  if (!is.null(groups)) {
    gp <- pair_index(length(groups))
    gn <- names(groups)
    truth <- unlist(lapply(seq_len(nrow(gp)), function(r) {
      i <- gp[r, 1]; j <- gp[r, 2]
      bi <- (i - 1) * k + seq_len(k); bj <- (j - 1) * k + seq_len(k)
      W <- crossprod(basis, vapply(seq_len(nrow(pr)), function(q) {
        w <- numeric(nrow(basis)); w[pr[q, 1]] <- 1; w[pr[q, 2]] <- -1; w
      }, numeric(nrow(basis))))
      cv <- colSums(W * (G_full[bi, bj] %*% W))
      vi <- colSums(W * (G_full[bi, bi] %*% W))
      vj <- colSums(W * (G_full[bj, bj] %*% W))
      stats::setNames(cv / sqrt(vi * vj),
                      paste0("rG_", gn[i], "_", gn[j], "[", lab, "]"))
    }))
  }
  if (!is.null(truth)) attr(out, "truth") <- truth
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
#' @family simulation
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
  if (any(c("repeated", "age", "groups") %in% attr(data, "design"))) {
    stop("simulate_trait() works on one record per individual without ",
         "`groups` or `ages`; add the trait before repeating records.",
         call. = FALSE)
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
  bt <- comp_to_proportion(params$mu, params$VA, params$VR, basis,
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
