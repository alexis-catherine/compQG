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
  blank <- is.na(colnames(Y)) | colnames(Y) == ""
  colnames(Y)[blank] <- paste0("p", which(blank))
  sums <- rowSums(Y)
  if (all(abs(sums - 100) < 1e-4)) {
    message("Every row of `", arg, "` sums to 100, so the parts were ",
            "treated as percentages.")
  } else if (any(abs(sums - 1) > 1e-6)) {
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

# Pedigree (internal). Returns a data frame with columns animal, dam, sire
# that MCMCglmm accepts: parent codes 0 or "" become NA, parents missing
# from the id column are added as founders, and parents come before their
# offspring. Columns named dam and sire (any case) are used by name, so
# pedigrees ordered id, sire, dam (as from visPedigree or pedigreemm) work;
# otherwise the first three columns are taken as id, dam, sire.
check_pedigree <- function(pedigree) {
  if (!is.data.frame(pedigree) && !is.matrix(pedigree)) {
    stop("`pedigree` must be a data frame.", call. = FALSE)
  }
  pedigree <- as.data.frame(pedigree)
  if (ncol(pedigree) < 3) {
    stop("`pedigree` needs three columns: id, dam, sire.", call. = FALSE)
  }
  lower <- tolower(names(pedigree))
  if (sum(lower == "dam") == 1 && sum(lower == "sire") == 1) {
    id_col <- which(!lower %in% c("dam", "sire"))[1]
    pedigree <- pedigree[, c(id_col, which(lower == "dam"),
                             which(lower == "sire"))]
  } else {
    pedigree <- pedigree[, 1:3]
  }
  names(pedigree) <- c("animal", "dam", "sire")
  pedigree[] <- lapply(pedigree, as_id)
  if (anyNA(pedigree$animal)) {
    stop("`pedigree` has missing ids.", call. = FALSE)
  }
  if (anyDuplicated(pedigree$animal)) {
    stop("`pedigree` has duplicated ids.", call. = FALSE)
  }
  for (p in c("dam", "sire")) {
    pedigree[[p]][pedigree[[p]] %in% c("0", "", "NA")] <- NA
  }
  # Parents that are not listed as individuals become founders.
  parents <- unique(stats::na.omit(c(pedigree$dam, pedigree$sire)))
  new_founders <- setdiff(parents, pedigree$animal)
  if (length(new_founders) > 0) {
    pedigree <- rbind(data.frame(animal = new_founders, dam = NA_character_,
                                 sire = NA_character_),
                      pedigree)
    message("Added ", length(new_founders), " parent(s) that were not listed ",
            "as individuals in `pedigree` as founders.")
  }
  # Put parents before offspring, by generation depth.
  depth <- pedigree_depth(pedigree)
  if (is.unsorted(depth)) {
    pedigree <- pedigree[order(depth), ]
  }
  rownames(pedigree) <- NULL
  pedigree
}

# Generation depth of each individual: 0 for founders, otherwise one more
# than the deeper parent (internal). Stops on a loop.
pedigree_depth <- function(pedigree) {
  n <- nrow(pedigree)
  dam <- match(pedigree$dam, pedigree$animal)
  sire <- match(pedigree$sire, pedigree$animal)
  depth <- integer(n)
  for (iter in seq_len(n + 1)) {
    d_dam <- ifelse(is.na(dam), -1L, depth[dam])
    d_sire <- ifelse(is.na(sire), -1L, depth[sire])
    new <- pmax(d_dam, d_sire) + 1L
    if (identical(new, depth)) return(depth)
    depth <- new
  }
  stop("`pedigree` has a loop: some individual is its own ancestor.",
       call. = FALSE)
}

# Ids as character, without scientific notation, so that numeric and
# character ids match (internal).
as_id <- function(x) {
  out <- if (is.numeric(x)) format(x, scientific = FALSE, trim = TRUE) else
    as.character(x)
  out[is.na(x)] <- NA
  out
}
