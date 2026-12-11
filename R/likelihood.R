# Marginal log-likelihood of a Gaussian fit, with the random effects
# integrated out: y ~ N(X b, Z G Z' + R). MCMCglmm's own DIC conditions on
# the random effects, which favours richer random-effect structures.
# Computed through the mixed model equations (Henderson):
#   log|V| = log|R| + log|G| + log|C|,  C = Z' R^-1 Z + G^-1
#   r' V^-1 r = r' R^-1 r - r' R^-1 Z C^-1 Z' R^-1 r
marginal_parts <- function(fit) {
  model <- fit$model
  if (!all(model$Residual$family == "gaussian")) {
    stop("The marginal likelihood needs an all-Gaussian model.",
         call. = FALSE)
  }
  if (is.null(fit$y)) {
    stop("`fit` was made by an older compQG; refit it.", call. = FALSE)
  }
  Z <- methods::as(model$Z, "CsparseMatrix")
  cn <- colnames(Z)
  nrl <- model$Random$nrl
  nfl <- model$Random$nfl
  n_terms <- length(nrl)
  terms <- names(fit$dims)[seq_len(n_terms)]
  start <- 0
  Ainv <- vector("list", n_terms)
  for (j in seq_len(n_terms)) {
    cols <- start + seq_len(nrl[j])
    prefix <- sub(paste0("^(.*?\\.", terms[j], "\\.).*$"), "\\1", cn[cols[1]])
    lv <- substring(cn[cols], nchar(prefix) + 1)
    gi <- model$ginverse[[terms[j]]]
    Ainv[[j]] <- if (is.null(gi)) {
      Matrix::Diagonal(nrl[j])
    } else {
      gi[match(lv, rownames(gi)), match(lv, rownames(gi))]
    }
    start <- start + nrl[j] * nfl[j]
  }
  logdet_Ainv <- vapply(Ainv, function(A) {
    as.numeric(Matrix::determinant(A, logarithm = TRUE)$modulus)
  }, numeric(1))
  list(y = fit$y, X = methods::as(model$X, "CsparseMatrix"), Z = Z,
       ZR = methods::as(model$ZR, "CsparseMatrix"), Ainv = Ainv,
       logdet_Ainv = logdet_Ainv, nrl = nrl, nfl = nfl,
       rnrl = model$Residual$nrl, n_terms = n_terms)
}

# -2 log-likelihood at fixed effects `b` and covariance matrices `V` (a list
# as fit_covariances() gives: random terms, then residual structures).
marginal_deviance <- function(parts, b, V) {
  nt <- parts$n_terms
  Ginv <- Matrix::bdiag(lapply(seq_len(nt), function(j) {
    kronecker(methods::as(solve(V[[j]]), "CsparseMatrix"), parts$Ainv[[j]])
  }))
  logdet_G <- sum(vapply(seq_len(nt), function(j) {
    parts$nrl[j] * as.numeric(determinant(V[[j]])$modulus) -
      nrow(V[[j]]) * parts$logdet_Ainv[j]
  }, numeric(1)))
  Rj <- V[nt + seq_along(parts$rnrl)]
  Sinv <- Matrix::bdiag(lapply(seq_along(Rj), function(j) {
    kronecker(methods::as(solve(Rj[[j]]), "CsparseMatrix"),
              Matrix::Diagonal(parts$rnrl[j]))
  }))
  logdet_R <- sum(vapply(seq_along(Rj), function(j) {
    parts$rnrl[j] * as.numeric(determinant(Rj[[j]])$modulus)
  }, numeric(1)))
  Rinv <- parts$ZR %*% Sinv %*% Matrix::t(parts$ZR)
  r <- parts$y - as.numeric(parts$X %*% b)
  Rr <- as.numeric(Rinv %*% r)
  ZRZ <- Matrix::crossprod(parts$Z, Rinv %*% parts$Z)
  C <- Matrix::forceSymmetric(ZRZ + Ginv)
  ch <- Matrix::Cholesky(C, LDL = FALSE)
  logdet_C <- 2 * sum(log(Matrix::diag(methods::as(ch, "CsparseMatrix"))))
  zr <- as.numeric(Matrix::crossprod(parts$Z, Rr))
  quad <- sum(r * Rr) - sum(zr * as.numeric(Matrix::solve(ch, zr)))
  length(r) * log(2 * pi) + logdet_R + logdet_G + logdet_C + quad
}

# DIC with the random effects integrated out, from `n_draws` posterior
# draws: Dbar + pD, with pD = Dbar - D(posterior means).
marginal_dic <- function(fit, n_draws = 100) {
  model <- fit$model
  parts <- marginal_parts(fit)
  p <- ncol(parts$X)
  n <- nrow(model$VCV)
  idx <- unique(round(seq(1, n, length.out = min(n_draws, n))))
  covs <- function(s) {
    draw_covariances(model, s, fit$dims, fit$structures)
  }
  D <- vapply(idx, function(s) {
    marginal_deviance(parts, model$Sol[s, seq_len(p)], covs(s))
  }, numeric(1))
  V_mean <- Reduce(function(a, b) Map(`+`, a, b), lapply(idx, covs))
  V_mean <- lapply(V_mean, `/`, length(idx))
  D_hat <- marginal_deviance(parts, colMeans(model$Sol[idx, seq_len(p),
                                                       drop = FALSE]), V_mean)
  pD <- mean(D) - D_hat
  c(DIC = mean(D) + pD, pD = pD)
}
