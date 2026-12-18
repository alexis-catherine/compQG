# Input checks. These are internal: users never call them directly, but
# every exported function runs its inputs through them so that errors are
# caught early, with a message that says how to fix the problem.

# Pedigree as MCMCglmm wants it: columns animal, dam, sire; unknown parents
# NA; missing founders added; parents before offspring.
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
  both <- intersect(stats::na.omit(pedigree$dam), stats::na.omit(pedigree$sire))
  if (length(both)) {
    stop("`pedigree` lists individuals as both a dam and a sire: ",
         paste(utils::head(both, 5), collapse = ", "),
         if (length(both) > 5) ", ...", call. = FALSE)
  }
  self <- which((!is.na(pedigree$dam) & pedigree$dam == pedigree$animal) |
                  (!is.na(pedigree$sire) & pedigree$sire == pedigree$animal))
  if (length(self)) {
    stop("`pedigree` lists some individuals as their own parent: ",
         paste(utils::head(pedigree$animal[self], 5), collapse = ", "), ".",
         call. = FALSE)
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
# than the deeper parent. Stops on a loop.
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
# character ids match.
as_id <- function(x) {
  out <- if (is.numeric(x)) format(x, scientific = FALSE, trim = TRUE) else
    as.character(x)
  out[is.na(x)] <- NA
  out
}

check_fit <- function(fit) {
  if (!inherits(fit, "comp_animal")) {
    stop("`fit` must come from fit_comp_animal().", call. = FALSE)
  }
}

# A relationship matrix or a phylogeny for `relmat`: its ids and the
# inverse relationship matrix MCMCglmm needs as `ginverse`.
check_relmat <- function(relmat) {
  if (inherits(relmat, "phylo")) {
    if (is.null(relmat$edge.length)) {
      stop("The phylogeny in `relmat` needs branch lengths.", call. = FALSE)
    }
    if (anyDuplicated(relmat$tip.label)) {
      stop("The phylogeny in `relmat` has duplicated tip labels.",
           call. = FALSE)
    }
    Ainv <- MCMCglmm::inverseA(relmat, nodes = "ALL", scale = TRUE)$Ainv
    return(list(ids = as_id(relmat$tip.label), Ainv = Ainv,
                type = "phylogeny"))
  }
  if (inherits(relmat, "Matrix")) relmat <- as.matrix(relmat)
  if (!is.matrix(relmat) || !is.numeric(relmat) ||
      nrow(relmat) != ncol(relmat)) {
    stop("`relmat` must be a square numeric matrix or a phylogeny.",
         call. = FALSE)
  }
  ids <- rownames(relmat)
  if (is.null(ids) || !identical(ids, colnames(relmat))) {
    stop("`relmat` needs the ids as identical row and column names.",
         call. = FALSE)
  }
  if (anyDuplicated(ids)) stop("`relmat` has duplicated ids.", call. = FALSE)
  if (max(abs(relmat - t(relmat))) > 1e-8 * max(abs(relmat))) {
    stop("`relmat` is not symmetric.", call. = FALSE)
  }
  R <- tryCatch(chol(relmat), error = function(e) NULL)
  if (is.null(R)) {
    stop("`relmat` is not positive definite. For a genomic relationship ",
         "matrix, add a small value to the diagonal, for example ",
         "`relmat + diag(0.01, nrow(relmat))`.", call. = FALSE)
  }
  Ainv <- chol2inv(R)
  dimnames(Ainv) <- list(ids, ids)
  Ainv <- methods::as(Matrix::Matrix(Ainv, sparse = TRUE), "generalMatrix")
  list(ids = as_id(ids), Ainv = Ainv, type = "matrix")
}

# `parts`: distinct column names, at least three. With two parts there is
# one log-ratio, which is an ordinary univariate trait.
check_parts <- function(parts) {
  if (!is.character(parts) || anyNA(parts) || any(parts == "")) {
    stop("`parts` must be column names of `data`.", call. = FALSE)
  }
  dup <- unique(parts[duplicated(parts)])
  if (length(dup)) {
    stop("`parts` has duplicates: ", paste(dup, collapse = ", "), ".",
         call. = FALSE)
  }
  if (length(parts) < 3) {
    stop("fit_comp_animal() needs at least 3 parts. With 2 parts, a and b, ",
         "there is a single log-ratio: fit log(a/b) as one Gaussian trait, ",
         "for example with MCMCglmm().", call. = FALSE)
  }
  invisible(TRUE)
}

# Enough records for a variance-component model: stop below 10, warn
# below 30.
check_record_count <- function(n) {
  if (n < 10) {
    stop("Only ", n, " record(s); fit_comp_animal() needs at least 10, and ",
         "many more for useful estimates of variance components.",
         call. = FALSE)
  }
  if (n < 30) {
    warning("Only ", n, " records: variance components will be estimated ",
            "very poorly.", call. = FALSE)
  }
  invisible(TRUE)
}
