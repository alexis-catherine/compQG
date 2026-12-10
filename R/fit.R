# Model fitting. Moved from sim_compGLMM.R section 5 (make_prior,
# fit_mv_animal). The wrapper's job is to hide the multivariate MCMCglmm
# formula and to remember the basis and the list of variance components, so
# that summaries can be mapped back.

#' Fit a compositional animal model
#'
#' Transforms the parts to ilr coordinates and fits a multivariate Gaussian
#' animal model with unstructured covariance matrices, using
#' [MCMCglmm::MCMCglmm()].
#'
#' The model is `cbind(z1, ..., z_{D-1}) ~ trait - 1` (plus
#' `trait:covariate` terms), `random = ~ us(trait):animal` (plus one
#' `us(trait):` term per extra random effect), `rcov = ~ us(trait):units`.
#'
#' Extra random effects named in `random` are grouping factors with
#' independent levels, such as dam identity for maternal effects or a
#' litter, cage or batch. They are not linked to the pedigree, so a
#' maternal *genetic* effect is not available here.
#'
#' The default chain is short, for a first look. For results to report, run
#' longer and thin more (for example `nitt = 203000, thin = 200`), and
#' check the effective sample sizes in `summary()`.
#'
#' @param data Data frame with one row per record.
#' @param parts Names of the columns of `data` holding the composition
#'   (proportions, percentages or counts). Each row is rescaled to sum to 1,
#'   so totals may differ between individuals; a warning reports the range
#'   of the row sums when that changes anything. Zeros are an error; see
#'   [replace_zeros()].
#' @param pedigree Data frame whose first three columns are id, dam, sire
#'   (in that order), with parents listed before offspring.
#' @param id Name of the column of `data` holding individual ids.
#' @param covariates Optional names of columns of `data` to include as
#'   fixed effects, each with a separate coefficient per ilr coordinate.
#' @param random Optional names of columns of `data` to include as extra
#'   random effects, each with its own unstructured covariance matrix.
#' @param by Optional name of a column of `data` (usually sex) that splits
#'   the records into groups with their own genetic and residual matrices.
#'   The additive genetic matrix becomes `us(trait:by)`, so it holds a full
#'   genetic matrix for each group plus the genetic covariances between
#'   groups, which relatives of different groups make estimable. Each group
#'   gets its own residual matrix, with no residual covariance between
#'   groups, since a record belongs to one group only. Each group also gets
#'   its own mean. Extra random effects stay shared across groups.
#' @param repeated Set to `TRUE` when individuals have more than one
#'   record. This adds a permanent-environment effect for each individual
#'   (reported as `permanent`), which keeps repeated records from being
#'   treated as independent.
#' @param basis ilr basis from [comp_ilr_basis()]. Defaults to the pivot basis
#'   in the order of `parts`. The summaries from [comp_posterior()] do not
#'   depend on this choice.
#' @param prior `"px"` (default): parameter-expanded prior on the
#'   random-effect covariances. `"iw"`: inverse-Wishart with an isotropic
#'   scale. In simulations (4 replicates, 1,200 animals, 50,000 iterations)
#'   `"iw"` pulled weak heritabilities up and genetic correlations toward
#'   zero, and its 95% intervals covered the truth 92% of the time against
#'   99% for `"px"`. `"px"` can mix more slowly, so check effective sample
#'   sizes. The same prior is used for every random effect.
#' @param nitt,burnin,thin MCMC iterations, burn-in and thinning interval.
#' @param progress Show a progress bar with an estimated time remaining?
#'   On by default in interactive sessions and off otherwise (scripts,
#'   tests, R CMD check). The chain then runs in a background R process,
#'   which needs the 'callr' and 'cli' packages; without them, MCMCglmm's
#'   own iteration counter is printed instead. Results are identical with
#'   and without the progress bar.
#' @param verbose Print MCMCglmm's own iteration counter? Ignored when
#'   `progress = TRUE`.
#' @param ... Further arguments passed to [MCMCglmm::MCMCglmm()].
#' @return An object of class `comp_animal`: a list with the MCMCglmm fit
#'   (`model`), the `basis`, the `parts`, the variance `components` and
#'   their dimensions (`dims`) in the order MCMCglmm stores them, the `by`
#'   column and its `levels` if used, and the `call`.
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
#' fit
#' }
fit_comp_animal <- function(data, parts, pedigree, id = "animal",
                            covariates = NULL, random = NULL, by = NULL,
                            repeated = FALSE, basis = NULL,
                            prior = c("px", "iw"),
                            nitt = 13000, burnin = 3000, thin = 10,
                            progress = interactive(), verbose = FALSE, ...) {
  prior <- match.arg(prior)
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  # MCMCglmm has no offset argument, and it silently ignores offset() terms
  # in a formula, so an offset would be dropped without any message. Stop
  # here and say so instead.
  dots <- names(list(...))
  if ("offset" %in% dots || any(grepl("offset\\(", covariates))) {
    stop("Offsets are not supported: MCMCglmm ignores them without warning, ",
         "so the model would be fitted as if there were no offset.\n",
         "For compositions, an offset for total counts or sequencing depth is ",
         "not needed: log-ratios do not depend on the row total. Any other ",
         "known effect can be subtracted from the ilr coordinates before ",
         "fitting, or added as a covariate.", call. = FALSE)
  }
  if (!is.null(by) && (length(by) != 1 || !is.character(by))) {
    stop("`by` must be a single column name.", call. = FALSE)
  }
  extra <- unique(c(covariates, random, by))
  missing_cols <- setdiff(c(parts, id, extra), names(data))
  if (length(missing_cols) > 0) {
    stop("Columns not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  ped <- check_pedigree(pedigree)
  if (!all(data[[id]] %in% ped$animal)) {
    stop("Some ids in `data` are not in `pedigree`.", call. = FALSE)
  }
  if (anyNA(data[extra])) {
    stop("Covariates and random-effect columns must not have missing values.",
         call. = FALSE)
  }
  has_repeats <- anyDuplicated(data[[id]]) > 0
  if (has_repeats && !repeated) {
    stop("Some individuals have more than one record. Set `repeated = TRUE` ",
         "to add a permanent-environment effect.", call. = FALSE)
  }
  if (repeated && !has_repeats) {
    stop("`repeated = TRUE`, but every individual has a single record, so a ",
         "permanent-environment effect cannot be estimated.", call. = FALSE)
  }

  Y <- check_composition(data[parts], arg = "data[parts]")
  D <- ncol(Y)
  if (is.null(basis)) basis <- comp_ilr_basis(D, parts = parts)
  check_basis(basis, D)
  rownames(basis) <- parts
  Z <- comp_ilr(Y, basis)
  k <- D - 1
  resp <- paste0("z", seq_len(k))

  # These names are used by the model itself, so user columns cannot have them.
  reserved <- intersect(extra, c("animal", "permanent", "trait", "units", resp))
  if (!is.null(by) && by %in% c(covariates, random)) {
    stop("`by` cannot also be a covariate or random effect; it already gets ",
         "its own mean and variance components.", call. = FALSE)
  }
  if (!is.null(by) && make.names(by) != by) {
    stop("The `by` column name must be a plain R name (letters, digits, ",
         "dots and underscores, not starting with a digit).", call. = FALSE)
  }
  if (length(reserved) > 0) {
    stop("Please rename these columns of `data`, whose names are used ",
         "internally: ", paste(reserved, collapse = ", "), call. = FALSE)
  }

  # MCMCglmm links data to the pedigree through a column called "animal".
  model_data <- data.frame(animal = data[[id]], unclass(Z)[, , drop = FALSE],
                           data[extra], stringsAsFactors = FALSE)
  names(model_data)[1 + seq_len(k)] <- resp
  # A second copy of the id, not linked to the pedigree, carries the
  # permanent-environment effect.
  if (repeated) model_data$permanent <- model_data$animal

  levels_by <- NULL
  if (!is.null(by)) {
    model_data[[by]] <- factor(data[[by]])
    levels_by <- levels(model_data[[by]])
    if (length(levels_by) < 2) {
      stop("`by` needs at least two groups.", call. = FALSE)
    }
    if (min(table(model_data[[by]])) < 10 * k) {
      warning("Some groups of `by` have fewer than ", 10 * k, " records; ",
              "their variance matrices will be poorly estimated.",
              call. = FALSE)
    }
  }
  n_groups <- max(1, length(levels_by))

  # Fixed effects: one mean per coordinate (and per group, with `by`), plus
  # a separate slope per coordinate for each covariate.
  means <- if (is.null(by)) "trait - 1" else paste0("trait:", by, " - 1")
  rhs <- c(means, if (length(covariates)) paste0("trait:", covariates))
  fixed <- as.formula(paste0("cbind(", paste(resp, collapse = ", "), ") ~ ",
                             paste(rhs, collapse = " + ")))

  # Random effects. With `by`, the genetic term covers trait x group, so it
  # is a (k * groups) square matrix.
  animal_term <- if (is.null(by)) "us(trait):animal" else
    paste0("us(trait:", by, "):animal")
  other_terms <- c(random, if (repeated) "permanent")
  random_formula <- as.formula(paste("~", paste(
    c(animal_term, if (length(other_terms)) paste0("us(trait):", other_terms)),
    collapse = " + ")))

  # Residuals: one matrix, or one per group.
  if (is.null(by)) {
    rcov_formula <- ~ us(trait):units
    units_names <- "units"
  } else {
    rcov_formula <- as.formula(paste("~", paste0(
      "us(at.level(", by, ", ", vapply(levels_by, deparse, ""),
      "):trait):units", collapse = " + ")))
    units_names <- paste0("units:", levels_by)
  }

  # Variance components, in the order MCMCglmm stores them: the random
  # terms in formula order, then the residual structures.
  components <- c("animal", other_terms, units_names)
  dims <- c(k * n_groups, rep(k, length(other_terms)), rep(k, length(units_names)))
  names(dims) <- components

  # Prior scale from the average coordinate variance. Using the trace keeps
  # the scale isotropic, so it does not favour any basis.
  scale <- mean(apply(Z, 2, var)) / 2

  mcmc_args <- c(
    list(fixed = fixed, random = random_formula, rcov = rcov_formula,
         family = rep("gaussian", k), pedigree = ped, data = model_data,
         prior = comp_prior(scale, prior,
                            g_dims = c(k * n_groups, rep(k, length(other_terms))),
                            r_dims = rep(k, length(units_names))),
         nitt = nitt, burnin = burnin, thin = thin),
    list(...))
  # Draw the chain's seed from the session's random stream, so that
  # set.seed() before this call makes the fit reproducible whether or not
  # the chain runs in a background process for the progress bar.
  seed <- sample.int(.Machine$integer.max, 1)
  model <- run_mcmcglmm(mcmc_args, seed, progress = progress,
                        verbose = verbose)

  if (ncol(model$VCV) != sum(dims^2)) {
    stop("Unexpected number of variance parameters in the fitted model.",
         call. = FALSE)
  }
  if (!is.null(by)) check_by_order(model, resp, by, levels_by)

  out <- list(model = model, basis = basis, parts = parts,
              covariates = covariates, components = components, dims = dims,
              by = by, levels = levels_by,
              groups = if (is.null(by)) NULL else model_data[[by]],
              n_records = nrow(model_data),
              n_individuals = length(unique(model_data$animal)),
              call = match.call())
  class(out) <- "comp_animal"
  out
}

# Priors (internal). `g_dims` and `r_dims` give the dimension of each
# random-effect and residual covariance matrix, in formula order. Every
# matrix gets the same isotropic scale.
comp_prior <- function(scale, prior = c("px", "iw"), g_dims, r_dims) {
  prior <- match.arg(prior)
  G <- lapply(g_dims, function(d) {
    g <- list(V = diag(d) * scale, nu = d)
    if (prior == "px") {
      g <- c(g, list(alpha.mu = rep(0, d), alpha.V = diag(d) * 1000))
    }
    g
  })
  names(G) <- paste0("G", seq_along(G))
  R <- lapply(r_dims, function(d) list(V = diag(d) * scale, nu = d))
  # MCMCglmm wants a single R prior as a plain list, several as R1, R2, ...
  if (length(R) == 1) R <- R[[1]] else names(R) <- paste0("R", seq_along(R))
  list(G = G, R = R)
}

# The code that splits the trait x group genetic matrix assumes the trait
# index runs fastest (z1:F, z2:F, ..., z1:M, z2:M, ...). Check that against
# MCMCglmm's own column names, so a change in MCMCglmm cannot silently
# scramble the blocks (internal).
check_by_order <- function(model, resp, by, levels_by) {
  lab <- as.vector(outer(paste0("trait", resp), paste0(by, levels_by),
                         paste, sep = ":"))
  expected <- paste0(rep(lab, times = length(lab)), ":",
                     rep(lab, each = length(lab)), ".animal")
  got <- colnames(model$VCV)[seq_along(expected)]
  if (!identical(got, expected)) {
    stop("MCMCglmm returned the trait x group genetic matrix in an ",
         "unexpected order; please report this.", call. = FALSE)
  }
  invisible(TRUE)
}

# Covariance matrices of posterior draw `s`, as a named list with one
# matrix per variance component (internal). MCMCglmm stores VCV as d^2
# columns per component, in the order of `dims`.
draw_covariances <- function(model, s, dims) {
  ends <- cumsum(dims^2)
  out <- lapply(seq_along(dims), function(j) {
    d <- dims[j]
    matrix(model$VCV[s, ends[j] - d^2 + seq_len(d^2)], d, d)
  })
  names(out) <- names(dims)
  out
}

# Fixed-effect design matrix of a fit (internal). MCMCglmm stacks the
# records trait by trait: all records for z1, then all records for z2, ...
fixed_design <- function(model) as.matrix(model$X)

# Predicted ilr-scale mean of every record from the fixed effects of
# posterior draw `s`: an n x k matrix (internal).
fixed_predictions <- function(model, X, k, s) {
  beta <- model$Sol[s, seq_len(ncol(X))]
  matrix(X %*% beta, ncol = k)
}

# Run MCMCglmm with `args` under `seed` (internal). With `progress`, the
# chain runs in a background R process and a cli progress bar follows the
# iteration counter that MCMCglmm prints every 1,000 iterations.
run_mcmcglmm <- function(args, seed, progress = FALSE, verbose = FALSE) {
  if (progress && !(requireNamespace("callr", quietly = TRUE) &&
                    requireNamespace("cli", quietly = TRUE))) {
    message("Install the 'callr' and 'cli' packages for a progress bar. ",
            "Showing MCMCglmm's iteration counter instead.")
    progress <- FALSE
    verbose <- TRUE
  }
  if (!progress) {
    return(withr::with_seed(seed, do.call(MCMCglmm::MCMCglmm,
                                          c(args, verbose = verbose))))
  }

  proc <- callr::r_bg(
    function(args, seed) {
      set.seed(seed)
      do.call(MCMCglmm::MCMCglmm, c(args, verbose = TRUE))
    },
    args = list(args = args, seed = seed),
    stdout = "|", stderr = "|", package = FALSE
  )
  # Stop the background chain if the user interrupts or anything fails.
  on.exit(if (proc$is_alive()) proc$kill(), add = TRUE)

  bar <- cli::cli_progress_bar(
    "Sampling", total = args$nitt, clear = TRUE,
    format = paste("Sampling {cli::pb_bar} {cli::pb_current}/{cli::pb_total}",
                   "iterations | ETA {cli::pb_eta}"))
  done <- 0
  while (proc$is_alive()) {
    proc$poll_io(500)
    done <- max(done, parse_iterations(proc$read_output_lines()))
    # cli closes a bar by itself once it reaches its total, so stop one
    # short of it until the chain has really finished.
    cli::cli_progress_update(id = bar, set = min(done, args$nitt - 1))
  }
  cli::cli_progress_done(id = bar)
  proc$get_result()   # re-raises any error from the background process
}

# Largest "MCMC iteration = N" count in MCMCglmm's printed output (internal).
parse_iterations <- function(lines) {
  hits <- regmatches(lines, regexpr("MCMC iteration = [0-9]+", lines))
  if (length(hits) == 0) return(0)
  max(as.numeric(sub("MCMC iteration = ", "", hits)))
}
