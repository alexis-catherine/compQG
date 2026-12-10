# Transforms between proportions and ilr coordinates.
#
# Convention used throughout the package: a composition is a numeric matrix
# with one row per individual and one column per part (D parts). Row totals
# may differ between individuals; every row is closed to sum to 1 on input. A basis `Psi` is a D x (D-1) matrix with orthonormal columns that each
# sum to zero (a "contrast matrix").

#' Orthonormal ilr basis
#'
#' Builds the pivot (Hron et al.) basis, in which coordinate `j` contrasts
#' part `j` with parts `j+1, ..., D`. Any other orthonormal basis of the same
#' space is a rotation of this one; pass `rotation` to get it.
#'
#' Heritabilities and genetic correlations of individual ilr coordinates
#' depend on the basis. The summaries reported by [comp_posterior()] do not.
#'
#' @param D Number of parts (at least 2).
#' @param rotation Optional `(D-1) x (D-1)` orthogonal matrix. The returned
#'   basis is `pivot %*% rotation`.
#' @param parts Optional part names, used as row names.
#' @return A `D x (D-1)` matrix.
#' @export
#' @examples
#' Psi <- comp_ilr_basis(4)
#' round(crossprod(Psi), 10)   # identity: columns are orthonormal
#' colSums(Psi)                # zero: columns are contrasts
comp_ilr_basis <- function(D, rotation = NULL, parts = NULL) {
  if (!is.numeric(D) || length(D) != 1 || D < 2) {
    stop("`D` must be a single number, at least 2.", call. = FALSE)
  }
  Psi <- matrix(0, D, D - 1)
  for (j in seq_len(D - 1)) {
    r <- D - j
    Psi[j, j] <- sqrt(r / (r + 1))
    Psi[(j + 1):D, j] <- -1 / sqrt(r * (r + 1))
  }
  if (!is.null(rotation)) {
    rotation <- as.matrix(rotation)
    if (!all(dim(rotation) == D - 1) ||
        !isTRUE(all.equal(crossprod(rotation), diag(D - 1),
                          check.attributes = FALSE))) {
      stop("`rotation` must be a (D-1) x (D-1) orthogonal matrix.", call. = FALSE)
    }
    Psi <- Psi %*% rotation
  }
  rownames(Psi) <- parts
  colnames(Psi) <- paste0("z", seq_len(D - 1))
  Psi
}

#' Isometric log-ratio transform and its inverse
#'
#' `comp_ilr()` maps proportions to ilr coordinates; `comp_ilr_inv()` maps them back.
#' The basis is stored as the `"basis"` attribute of the result of `comp_ilr()`,
#' so `comp_ilr_inv(comp_ilr(Y))` needs no extra arguments.
#'
#' @param Y Matrix or data frame of parts (proportions, percentages or
#'   counts), one row per individual and one column per part. Each row is
#'   rescaled to sum to 1; a warning reports the range of the row sums when
#'   that changes anything. Zeros are not allowed (see [replace_zeros()]).
#' @param basis A basis from [comp_ilr_basis()]. Defaults to the pivot basis.
#' @return `comp_ilr()`: an `n x (D-1)` matrix with attribute `"basis"`.
#'   `comp_ilr_inv()`: an `n x D` matrix of proportions.
#' @export
#' @examples
#' Y <- rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8))
#' Z <- comp_ilr(Y)
#' Z
#' comp_ilr_inv(Z)
comp_ilr <- function(Y, basis = NULL) {
  Y <- check_composition(Y)
  if (is.null(basis)) basis <- comp_ilr_basis(ncol(Y), parts = colnames(Y))
  check_basis(basis, ncol(Y))
  Z <- clr(Y) %*% basis
  colnames(Z) <- colnames(basis)
  attr(Z, "basis") <- basis
  Z
}

#' @rdname comp_ilr
#' @param Z Matrix (or vector, for one individual) of ilr coordinates.
#' @export
comp_ilr_inv <- function(Z, basis = attr(Z, "basis")) {
  if (is.null(basis)) {
    stop("No basis supplied, and `Z` has no \"basis\" attribute.", call. = FALSE)
  }
  Z <- matrix(as.numeric(Z), ncol = ncol(basis))
  Y <- closure(exp(Z %*% t(basis)))
  colnames(Y) <- rownames(basis)
  Y
}

#' Replace zeros in a composition
#'
#' Two methods are available.
#'
#' * `"multiplicative"` (Martin-Fernandez et al. 2003): each zero becomes
#'   `delta`, and the non-zero parts in that row are shrunk so the row still
#'   sums to 1. Ratios among the non-zero parts are unchanged, and rows
#'   without zeros are left alone.
#' * `"squeeze"` (Smithson and Verkuilen 2006, the "lemon squeezer"): every
#'   row, with or without zeros, is moved slightly toward the equal
#'   composition, `y' = (y (N - 1) + 1/D) / N`, where `N` is the number of
#'   rows and `D` the number of parts. For two parts this is exactly their
#'   `(y (N - 1) + 1/2) / N`. It needs no tuning value, but it changes the
#'   ratios among non-zero parts, and the amount of change depends on how
#'   many rows are in `Y`, so the same individual gets a different value if
#'   the data set grows. Apply it once to the full data set.
#'
#' Either choice affects log-ratios that involve the replaced parts, so it is
#' worth checking that conclusions are stable across methods and values of
#' `delta`.
#'
#' @param Y Matrix or data frame of parts (proportions, percentages or
#'   counts). Each row is first rescaled to sum to 1, with a warning when
#'   that changes anything.
#' @param delta Replacement value on the proportion scale, for
#'   `method = "multiplicative"`.
#' @param method `"multiplicative"` or `"squeeze"`.
#' @return A matrix of proportions with no zeros.
#' @export
#' @examples
#' Y <- rbind(c(0.6, 0.4, 0), c(0.2, 0.3, 0.5))
#' replace_zeros(Y, delta = 1e-3)
#' replace_zeros(Y, method = "squeeze")
replace_zeros <- function(Y, delta = 1e-3,
                          method = c("multiplicative", "squeeze")) {
  method <- match.arg(method)
  Y <- check_composition(Y, allow_zeros = TRUE)
  if (method == "squeeze") {
    N <- nrow(Y)
    if (N < 2) {
      stop("`method = \"squeeze\"` needs at least two rows, because the ",
           "amount of squeezing depends on the number of rows.", call. = FALSE)
    }
    # A weighted average of each row and the equal composition (1/D each),
    # with weight 1/N on the equal composition. Rows still sum to 1.
    return(Y * (N - 1) / N + 1 / (ncol(Y) * N))
  }
  is_zero <- Y == 0
  n_zero <- rowSums(is_zero)
  if (any(delta * n_zero >= 1)) {
    stop("`delta` is too large: delta times the number of zeros in a row ",
         "must be below 1.", call. = FALSE)
  }
  for (i in which(n_zero > 0)) {
    z <- is_zero[i, ]
    Y[i, !z] <- Y[i, !z] * (1 - delta * sum(z))
    Y[i, z] <- delta
  }
  Y
}

# ---- internal helpers (not exported, so no @export) ------------------------

# Rescale rows to sum to 1.
closure <- function(X) X / rowSums(X)

# Centred log-ratio of each row.
clr <- function(Y) {
  L <- log(Y)
  L - rowMeans(L)
}

# Jacobian of comp_ilr_inv at composition y (draft eq 29): (diag(y) - y y^T) Psi.
ilr_jacobian <- function(y, basis) (diag(y) - tcrossprod(y)) %*% basis

# Variation matrix T from an ilr-scale covariance V (draft eq 20):
# T[i, j] = Var(log(y_i / y_j)).
variation_matrix <- function(V, basis) {
  C <- basis %*% V %*% t(basis)
  d <- diag(C)
  outer(d, d, "+") - 2 * C
}

# All pairs i < j, as a two-column matrix.
pair_index <- function(D) t(utils::combn(D, 2))
