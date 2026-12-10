# Input checks. These are internal: users never call them directly, but
# every exported function runs its inputs through them so that errors are
# caught early, with a message that says how to fix the problem.

# Returns Y as a numeric matrix with rows summing to 1. Rows that do not
# already sum to 1 are rescaled, with a warning.
check_composition <- function(Y, allow_zeros = FALSE, arg = "Y") {
  if (is.data.frame(Y)) {
    if (!all(vapply(Y, is.numeric, logical(1)))) {
      stop("All columns of `", arg, "` must be numeric.", call. = FALSE)
    }
    Y <- as.matrix(Y)
  }
  if (!is.matrix(Y) || !is.numeric(Y)) {
    stop("`", arg, "` must be a numeric matrix or data frame.", call. = FALSE)
  }
  if (ncol(Y) < 2) {
    stop("`", arg, "` needs at least two parts (columns).", call. = FALSE)
  }
  if (anyNA(Y)) {
    stop("`", arg, "` contains missing values.", call. = FALSE)
  }
  if (any(Y < 0)) {
    stop("`", arg, "` contains negative values.", call. = FALSE)
  }
  if (!allow_zeros && any(Y == 0)) {
    zero_cols <- colSums(Y == 0)
    if (!is.null(colnames(Y))) {
      where <- paste0(colnames(Y)[zero_cols > 0], " (", zero_cols[zero_cols > 0],
                      ")", collapse = ", ")
    } else {
      where <- paste0("column ", which(zero_cols > 0), " (",
                      zero_cols[zero_cols > 0], ")", collapse = ", ")
    }
    stop("`", arg, "` contains ", sum(zero_cols), " zero(s), which have no ",
         "log-ratio. Zeros by part: ", where, ".\n",
         "Replace them first, for example with\n  ", arg, " <- replace_zeros(",
         arg, ", delta = 1e-3)\nand check that results are stable across a few ",
         "values of `delta`.", call. = FALSE)
  }
  if (any(rowSums(Y) == 0)) {
    stop("Some rows of `", arg, "` are all zero.", call. = FALSE)
  }
  if (is.null(colnames(Y))) colnames(Y) <- paste0("p", seq_len(ncol(Y)))
  sums <- rowSums(Y)
  if (any(abs(sums - 1) > 1e-6)) {
    warning("Rows of `", arg, "` do not sum to 1 (row sums range from ",
            signif(min(sums), 4), " to ", signif(max(sums), 4),
            "), so they were rescaled. Check that no part is missing.",
            call. = FALSE)
  }
  Y / sums
}

check_basis <- function(basis, D) {
  ok <- is.matrix(basis) && nrow(basis) == D && ncol(basis) == D - 1 &&
    isTRUE(all.equal(crossprod(basis), diag(D - 1), check.attributes = FALSE)) &&
    isTRUE(all.equal(unname(colSums(basis)), rep(0, D - 1)))
  if (!ok) {
    stop("`basis` must be a ", D, " x ", D - 1, " matrix with orthonormal ",
         "columns that sum to zero; see comp_ilr_basis().", call. = FALSE)
  }
  invisible(TRUE)
}

# Pedigree: first three columns are id, dam, sire (MCMCglmm's convention).
check_pedigree <- function(pedigree) {
  if (!is.data.frame(pedigree) && !is.matrix(pedigree)) {
    stop("`pedigree` must be a data frame.", call. = FALSE)
  }
  pedigree <- as.data.frame(pedigree)
  if (ncol(pedigree) < 3) {
    stop("`pedigree` needs three columns: id, dam, sire.", call. = FALSE)
  }
  pedigree <- pedigree[, 1:3]
  names(pedigree) <- c("animal", "dam", "sire")
  if (anyDuplicated(pedigree$animal)) {
    stop("`pedigree` has duplicated ids.", call. = FALSE)
  }
  pedigree
}
