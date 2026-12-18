# Transforms between proportions and ilr coordinates. A composition is an
# n x D matrix, closed to sum to 1; a basis is a D x (D-1) matrix with
# orthonormal columns that sum to zero.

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
#' @family composition tools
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
  attr(Psi, "contrasts") <- contrast_labels(Psi)
  Psi
}

#' Balance basis from a sequential binary partition
#'
#' Builds an ilr basis whose coordinates are "balances": each one contrasts
#' one group of parts with another, such as myeloid against lymphoid cells,
#' then neutrophils against monocytes within the myeloid group. Use it when
#' each coordinate should answer a question you care about. Then the
#' heritability of each coordinate, from `compQG(fit, coords = TRUE)`, is
#' the heritability of that particular split.
#'
#' The partition is a matrix with one row per part and one column per split.
#' In each column, `1` marks the parts in the first group, `-1` those in the
#' second, and `0` the parts not involved in that split. The splits must be
#' nested: each split divides one group made by an earlier split, until
#' every part stands alone. With `D` parts there are `D - 1` splits.
#'
#' Balance `j` is
#' `sqrt(r s / (r + s)) * log(g(first group) / g(second group))`, where `g()`
#' is the geometric mean and `r` and `s` are the group sizes.
#'
#' @param partition Matrix of `1`, `-1` and `0`, with one row per part
#'   (rows named after the parts) and `D - 1` columns.
#' @return A `D x (D-1)` basis, like [comp_ilr_basis()], with the contrast
#'   each coordinate represents in `attr(basis, "contrasts")`.
#' @seealso `vignette("custom-bases")`.
#' @family composition tools
#' @export
#' @examples
#' partition <- cbind(
#'   myeloid_vs_lymphoid = c(neut = 1, mono = 1, eos = 1, lymph = -1),
#'   neut_vs_mono_eos    = c(1, -1, -1, 0),
#'   mono_vs_eos         = c(0, 1, -1, 0))
#' rownames(partition) <- c("neut", "mono", "eos", "lymph")
#' basis <- comp_sbp_basis(partition)
#' attr(basis, "contrasts")
comp_sbp_basis <- function(partition) {
  partition <- as.matrix(partition)
  D <- nrow(partition)
  if (D < 2 || ncol(partition) != D - 1 ||
      !all(partition %in% c(-1, 0, 1))) {
    stop("`partition` must have one row per part, one column fewer than ",
         "rows, and contain only 1, -1 and 0.", call. = FALSE)
  }
  if (is.null(rownames(partition))) {
    stop("Name the rows of `partition` after the parts.", call. = FALSE)
  }
  basis <- matrix(0, D, D - 1, dimnames = list(rownames(partition), NULL))
  for (j in seq_len(D - 1)) {
    pos <- partition[, j] == 1
    neg <- partition[, j] == -1
    r <- sum(pos); s <- sum(neg)
    if (r == 0 || s == 0) {
      stop("Split ", j, " needs at least one part on each side.", call. = FALSE)
    }
    basis[pos, j] <- sqrt(s / (r * (r + s)))
    basis[neg, j] <- -sqrt(r / (s * (r + s)))
  }
  colnames(basis) <- paste0("z", seq_len(D - 1))
  ok <- isTRUE(all.equal(crossprod(basis), diag(D - 1),
                         check.attributes = FALSE))
  if (!ok) {
    stop("The splits in `partition` are not nested.", call. = FALSE)
  }
  attr(basis, "contrasts") <- contrast_labels(basis)
  basis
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
#'   that changes anything. Zeros are not allowed (see [comp_replace_zeros()]).
#' @param basis A basis from [comp_ilr_basis()]. Defaults to the pivot basis.
#'   If its rows are named, they are matched to the columns of `Y` by name,
#'   and names that do not match are an error. Row names 1, 2, ... (as
#'   from `compositions::ilrBase()`) count as no names.
#' @return `comp_ilr()`: an `n x (D-1)` matrix with attribute `"basis"`.
#'   `comp_ilr_inv()`: an `n x D` matrix of proportions.
#' @seealso `vignette("compositional-primer")`.
#' @family composition tools
#' @export
#' @examples
#' Y <- rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8))
#' Z <- comp_ilr(Y)
#' Z
#' comp_ilr_inv(Z)
comp_ilr <- function(Y, basis = NULL) {
  # Unnamed parts get names p1, p2, ...; a named basis is then used by
  # position, as there are no part names to match it to.
  named <- !is.null(colnames(Y))
  Y <- check_composition(Y)
  if (is.null(basis)) basis <- comp_ilr_basis(ncol(Y), parts = colnames(Y))
  check_basis(basis, ncol(Y))
  basis <- match_basis(basis, if (named) colnames(Y))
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
#' @seealso `vignette("compositional-primer")`, section 7, and `vignette("troubleshooting")`.
#' @family composition tools
#' @export
#' @examples
#' Y <- rbind(c(0.6, 0.4, 0), c(0.2, 0.3, 0.5))
#' comp_replace_zeros(Y, delta = 1e-3)
#' comp_replace_zeros(Y, method = "squeeze")
comp_replace_zeros <- function(Y, delta = 1e-3,
                          method = c("multiplicative", "squeeze")) {
  method <- match.arg(method)
  Y <- check_composition(Y, allow_zeros = TRUE)
  is_zero <- Y == 0
  counts <- colSums(is_zero)
  if (any(is_zero)) {
    message("Replacing ", sum(is_zero), " zeros in ",
            sum(rowSums(is_zero) > 0), " rows (",
            paste(names(counts)[counts > 0], counts[counts > 0],
                  sep = ": ", collapse = ", "), ").")
  }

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

# Describe each basis column as "first group / second group" when it is a
# balance (equal weights within each side); otherwise use its column name.
contrast_labels <- function(basis) {
  parts <- rownames(basis)
  if (is.null(parts)) parts <- paste0("p", seq_len(nrow(basis)))
  vapply(seq_len(ncol(basis)), function(j) {
    b <- basis[, j]
    pos <- b > 1e-12
    neg <- b < -1e-12
    is_balance <- diff(range(b[pos])) < 1e-9 && diff(range(b[neg])) < 1e-9
    if (!is_balance) return(paste0("z", j))
    paste0(paste(parts[pos], collapse = "+"), " / ",
           paste(parts[neg], collapse = "+"))
  }, character(1))
}

# If the rows of the basis are named, match them to `parts` by name and put
# them in the order of `parts`, keeping the contrast labels. Names that do
# not match are an error, since using the rows in the order given would
# attach each contrast to the wrong parts. A basis without row names, or
# with row names 1, 2, ..., D (or parts without names), is used by
# position.
match_basis <- function(basis, parts) {
  rows <- rownames(basis)
  if (is.null(rows) || is.null(parts) || identical(rows, parts)) {
    return(basis)
  }
  # Row names 1, 2, ..., D, as from compositions::ilrBase(), are positions,
  # not part names, unless the parts themselves are called that.
  if (identical(rows, as.character(seq_len(nrow(basis)))) &&
      !setequal(rows, parts)) {
    return(basis)
  }
  extra <- setdiff(rownames(basis), parts)
  missing <- setdiff(parts, rownames(basis))
  if (length(extra) || length(missing) || anyDuplicated(rownames(basis))) {
    q <- function(x) paste0('"', x, '"', collapse = ", ")
    stop("Basis row names do not match the parts: ",
         if (length(extra)) paste(q(extra), if (length(extra) == 1)
           "matches no part" else "match no part"),
         if (length(extra) && length(missing)) "; ",
         if (length(missing)) paste(q(missing), if (length(missing) == 1)
           "has no basis row" else "have no basis row"),
         if (!length(extra) && !length(missing)) "duplicated row names",
         ".", call. = FALSE)
  }
  lab <- attr(basis, "contrasts")
  basis <- basis[parts, , drop = FALSE]
  attr(basis, "contrasts") <- if (is.null(lab)) contrast_labels(basis) else lab
  basis
}
