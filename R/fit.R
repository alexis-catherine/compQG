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
#' check the effective sample sizes in [compQG()].
#'
#' @param data Data frame with one row per record.
#' @param parts Names of the columns of `data` holding the composition
#'   (proportions, percentages or counts). Each row is rescaled to sum to 1,
#'   so totals may differ between individuals; a warning reports the range
#'   of the row sums when that changes anything. Rows that all sum to 100
#'   are taken as percentages, with a message instead. List every part,
#'   including any remainder (such as water in milk), since a missing part
#'   changes every log-ratio. Zeros are an error; see [replace_zeros()].
#' @param pedigree Data frame of id, dam and sire. Columns named `dam` and
#'   `sire` (in any case) are found by name, with the first other column
#'   as the id; otherwise the first three columns are taken as id, dam,
#'   sire. Parent codes `0`, `""` and `NA` mean unknown. Parents that are
#'   not listed as individuals are added as founders, and the pedigree is
#'   sorted so parents come before offspring.
#' @param id Name of the column of `data` holding individual ids, which
#'   must match the pedigree ids.
#' @param covariates Optional names of columns of `data` to include as
#'   fixed effects, each with a separate coefficient per ilr coordinate.
#'   Numeric covariates are used as they are unless `scale_covariates =
#'   TRUE`.
#' @param scale_covariates If `TRUE`, each numeric covariate is passed
#'   through [scale()] (centred, and divided by its standard deviation)
#'   before fitting; the centres and scales are kept in
#'   `fit$covariate_scaling`. Use it for covariates with a large mean and a
#'   small spread, such as birth year, which can otherwise make MCMCglmm's
#'   equations numerically singular. Only the meaning of the slopes in
#'   `fit$model$Sol` changes (per standard deviation instead of per unit);
#'   the summaries are the same either way. With `FALSE` (default), a
#'   warning suggests it when a covariate looks likely to cause trouble.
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
#' @param basis ilr basis from [comp_ilr_basis()] or [comp_sbp_basis()]. If
#'   its rows are named after the parts, they are matched to `parts` by
#'   name; otherwise they are taken in the order of `parts`. Defaults to
#'   the pivot basis
#'   in the order of `parts`. The summaries from [comp_posterior()] do not
#'   depend on this choice.
#' @param traits Optional names of numeric columns of `data` holding other
#'   traits, such as body mass index, to model jointly with the
#'   composition. The genetic and residual matrices then cover the ilr
#'   coordinates and these traits together, and [compQG()] reports each
#'   trait's heritability, its genetic correlation with each part's
#'   proportion and with each log-ratio, and the share of its genetic
#'   variance explained by the composition's genetic values. Missing
#'   values in these traits are allowed (MCMCglmm imputes them). Each
#'   trait is centred and rescaled to the average variance of the ilr
#'   coordinates before fitting, so the shared prior suits both; the
#'   centres and scales are kept in `fit$trait_scaling`. None of the
#'   reported summaries depend on this rescaling.
#' @param trait_family Family of each outside trait: `"gaussian"`
#'   (default), `"poisson"` for counts, or `"threshold"` for binary or
#'   ordered categories (a probit liability model). Give one value for all
#'   traits or one per trait. Non-Gaussian traits are not rescaled. Their
#'   heritabilities and genetic correlations are on the latent scale (the
#'   log scale for `"poisson"`, the liability scale for `"threshold"`); the
#'   QGglmm package converts latent-scale parameters to the observed scale.
#'   For `"threshold"` traits the residual variance cannot be estimated and
#'   is fixed at 1, so these traits are placed after all others in the
#'   model (MCMCglmm's `fix` applies to the last block). Non-Gaussian
#'   traits mix more slowly, so run longer chains.
#' @param drop_incomplete If `FALSE` (default), stop when some records have
#'   missing parts, covariates or ids, or ids not in the pedigree, with a
#'   count of each. If `TRUE`, drop those records and report how many.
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
                            traits = NULL, trait_family = "gaussian",
                            drop_incomplete = FALSE,
                            scale_covariates = FALSE,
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
  if (!is.null(traits)) {
    if (!is.character(traits) || anyDuplicated(traits)) {
      stop("`traits` must be distinct column names.", call. = FALSE)
    }
    clash <- intersect(traits, c(parts, extra, id))
    if (length(clash)) {
      stop("`traits` cannot also be parts, covariates, random effects, `by` ",
           "or the id: ", paste(clash, collapse = ", "), call. = FALSE)
    }
  }
  if (length(id) != 1 || !is.character(id)) {
    stop("`id` must be a single column name.", call. = FALSE)
  }
  if (!id %in% names(data)) {
    guess <- names(data)[tolower(names(data)) %in%
                           c("id", "animal", "ind", "individual", "cow",
                             "animal_id", "animalid")]
    stop("`data` has no column `", id, "` holding individual ids. ",
         if (length(guess)) paste0("Did you mean `id = \"", guess[1], "\"`? ")
         else "Name the id column with `id = `. ",
         "The ids must match the first column of `pedigree`.", call. = FALSE)
  }
  missing_cols <- setdiff(c(parts, extra, traits), names(data))
  if (length(missing_cols) > 0) {
    stop("Columns not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  ped <- check_pedigree(pedigree)
  data[[id]] <- as_id(data[[id]])

  # Records that cannot be used: missing values, or ids not in the pedigree.
  # Report them, and drop them if asked to.
  problems <- list(
    "missing values in `parts`" = !stats::complete.cases(data[parts]),
    "missing covariate, random-effect or `by` values" =
      if (length(extra)) !stats::complete.cases(data[extra]) else
        rep(FALSE, nrow(data)),
    "missing id" = is.na(data[[id]]),
    "id not in `pedigree`" = !is.na(data[[id]]) & !data[[id]] %in% ped$animal)
  families <- c("gaussian", "poisson", "threshold")
  if (length(traits)) {
    if (!length(trait_family) %in% c(1, length(traits)) ||
        !all(trait_family %in% families)) {
      stop("`trait_family` must be one of ",
           paste0('"', families, '"', collapse = ", "),
           ", given once or once per trait.", call. = FALSE)
    }
    trait_family <- rep_len(trait_family, length(traits))
    for (j in seq_along(traits)) {
      x <- data[[traits[j]]]
      if (trait_family[j] == "threshold") {
        if (is.logical(x)) x <- as.integer(x)
        if (is.factor(x)) x <- as.integer(x) - 1L
        if (!is.numeric(x) || any(x != round(x), na.rm = TRUE) ||
            length(unique(stats::na.omit(x))) < 2) {
          stop("Threshold trait `", traits[j], "` must be binary or ordered ",
               "categories (0/1, logical, or a factor).", call. = FALSE)
        }
        data[[traits[j]]] <- x
      } else if (!is.numeric(x)) {
        stop("`traits` must be numeric columns: ", traits[j], call. = FALSE)
      } else if (trait_family[j] == "poisson" &&
                 any(x < 0 | x != round(x), na.rm = TRUE)) {
        stop("Poisson trait `", traits[j], "` must hold non-negative whole ",
             "numbers (counts).", call. = FALSE)
      }
    }
    # Gaussian traits first, then Poisson, then threshold, so the fixed
    # residual variances of threshold traits form the last block.
    ord <- order(match(trait_family, families))
    traits <- traits[ord]
    trait_family <- trait_family[ord]
  } else {
    trait_family <- NULL
  }
  bad <- Reduce(`|`, problems)
  if (any(bad)) {
    counts <- vapply(problems, sum, numeric(1))
    counts <- counts[counts > 0]
    detail <- paste0(counts, " with ", names(counts), collapse = "; ")
    if (!drop_incomplete) {
      stop(sum(bad), " of ", nrow(data), " records cannot be used: ", detail,
           ".\nSet `drop_incomplete = TRUE` to drop them.", call. = FALSE)
    }
    message("Dropped ", sum(bad), " of ", nrow(data), " records: ", detail,
            ".")
    data <- data[!bad, , drop = FALSE]
    if (nrow(data) == 0) stop("No records left.", call. = FALSE)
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
  user_basis <- !is.null(basis)
  if (is.null(basis)) basis <- comp_ilr_basis(D, parts = parts)
  check_basis(basis, D)
  # A named basis is matched to the parts by name, so its row order does
  # not have to follow `parts`.
  basis <- match_basis(basis, parts)
  rownames(basis) <- parts
  attr(basis, "contrasts") <- contrast_labels(basis)
  Z <- comp_ilr(Y, basis)
  k <- D - 1
  resp <- paste0("z", seq_len(k))

  # These names are used by the model itself, so user columns cannot have them.
  reserved <- intersect(c(extra, traits),
                        c("animal", "permanent", "trait", "units", resp))
  if (length(traits) && any(make.names(traits) != traits)) {
    stop("`traits` names must be plain R names (letters, digits, dots and ",
         "underscores, not starting with a digit).", call. = FALSE)
  }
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
  # Outside traits: centre them and rescale them to the average variance of
  # the ilr coordinates, so the isotropic prior suits every response.
  trait_scaling <- NULL
  if (length(traits)) {
    target_sd <- sqrt(mean(apply(Z, 2, var)))
    trait_scaling <- list()
    for (v in traits[trait_family == "gaussian"]) {
      x <- data[[v]]
      if (sum(!is.na(x)) < 3 || stats::sd(x, na.rm = TRUE) == 0) {
        stop("Trait `", v, "` needs at least three distinct values.",
             call. = FALSE)
      }
      ctr <- mean(x, na.rm = TRUE)
      sc <- stats::sd(x, na.rm = TRUE) / target_sd
      trait_scaling[[v]] <- c(centre = ctr, scale = sc)
      model_data[[v]] <- (x - ctr) / sc
    }
    for (v in traits[trait_family != "gaussian"]) model_data[[v]] <- data[[v]]
  }
  resp_all <- c(resp, traits)
  m <- length(resp_all)
  check_covariates(model_data, covariates, by, scale_covariates)
  covariate_scaling <- NULL
  if (scale_covariates) {
    covariate_scaling <- list()
    for (v in covariates[vapply(model_data[covariates], is.numeric,
                                logical(1))]) {
      x <- scale(model_data[[v]])
      covariate_scaling[[v]] <- c(centre = attr(x, "scaled:center"),
                                  scale = attr(x, "scaled:scale"))
      model_data[[v]] <- as.numeric(x)
    }
  }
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
  fixed <- as.formula(paste0("cbind(", paste(resp_all, collapse = ", "), ") ~ ",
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
  dims <- c(m * n_groups, rep(m, length(other_terms)), rep(m, length(units_names)))
  names(dims) <- components

  # Prior scale from the average coordinate variance. Using the trace keeps
  # the scale isotropic, so it does not favour any basis.
  scale <- mean(apply(Z, 2, var)) / 2
  # Non-Gaussian traits live on a latent scale with residual variance near
  # 1 (fixed at 1 for threshold traits), so their prior scale is 1.
  scale <- c(rep(scale, k), ifelse(trait_family == "gaussian", scale, 1))
  fix <- if (any(trait_family == "threshold")) {
    k + which(trait_family == "threshold")[1]
  } else NULL

  mcmc_args <- c(
    list(fixed = fixed, random = random_formula, rcov = rcov_formula,
         family = c(rep("gaussian", k), trait_family), pedigree = ped,
         data = model_data,
         prior = comp_prior(scale, prior,
                            g_dims = c(m * n_groups, rep(m, length(other_terms))),
                            r_dims = rep(m, length(units_names)), fix = fix),
         nitt = nitt, burnin = burnin, thin = thin),
    list(...))
  # Draw the chain's seed from the session's random stream, so that
  # set.seed() before this call makes the fit reproducible whether or not
  # the chain runs in a background process for the progress bar.
  seed <- sample.int(.Machine$integer.max, 1)
  model <- run_mcmcglmm(mcmc_args, seed, scaled = scale_covariates,
                        progress = progress,
                        verbose = verbose)

  if (ncol(model$VCV) != sum(dims^2)) {
    stop("Unexpected number of variance parameters in the fitted model.",
         call. = FALSE)
  }
  if (!is.null(by)) check_by_order(model, resp_all, by, levels_by)

  out <- list(model = model, basis = basis, user_basis = user_basis,
              parts = parts, traits = traits, trait_family = trait_family,
              trait_scaling = trait_scaling,
              covariates = covariates, covariate_scaling = covariate_scaling,
              components = components, dims = dims,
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
comp_prior <- function(scale, prior = c("px", "iw"), g_dims, r_dims,
                       fix = NULL) {
  prior <- match.arg(prior)
  # `scale` is one value, or one per response; with `by` the genetic matrix
  # repeats the responses once per group (trait index fastest).
  G <- lapply(g_dims, function(d) {
    g <- list(V = diag(rep_len(scale, d), d), nu = d)
    if (prior == "px") {
      g <- c(g, list(alpha.mu = rep(0, d), alpha.V = diag(d) * 1000))
    }
    g
  })
  names(G) <- paste0("G", seq_along(G))
  R <- lapply(r_dims, function(d) {
    rr <- list(V = diag(rep_len(scale, d), d), nu = d)
    if (!is.null(fix)) rr$fix <- fix
    rr
  })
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

# Predicted mean of every record from the fixed effects of posterior draw
# `s`: an n x m matrix, one column per response (the k ilr coordinates,
# then any outside traits) (internal).
fixed_predictions <- function(model, X, k, s) {
  beta <- model$Sol[s, seq_len(ncol(X))]
  matrix(X %*% beta, ncol = k)
}

# Run MCMCglmm with `args` under `seed` (internal). With `progress`, the
# chain runs in a background R process and a cli progress bar follows the
# iteration counter that MCMCglmm prints every 1,000 iterations.
run_mcmcglmm <- function(args, seed, progress = FALSE, verbose = FALSE,
                         scaled = TRUE) {
  on_error <- function(e) mcmcglmm_error(e, scaled)
  if (progress && !(requireNamespace("callr", quietly = TRUE) &&
                    requireNamespace("cli", quietly = TRUE))) {
    message("Install the 'callr' and 'cli' packages for a progress bar. ",
            "Showing MCMCglmm's iteration counter instead.")
    progress <- FALSE
    verbose <- TRUE
  }
  if (!progress) {
    return(tryCatch(
      withr::with_seed(seed, do.call(MCMCglmm::MCMCglmm,
                                     c(args, verbose = verbose))),
      error = on_error))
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
  # get_result() re-raises any error from the background process.
  tryCatch(proc$get_result(), error = on_error)
}

# Largest "MCMC iteration = N" count in MCMCglmm's printed output (internal).
parse_iterations <- function(lines) {
  hits <- regmatches(lines, regexpr("MCMC iteration = [0-9]+", lines))
  if (length(hits) == 0) return(0)
  max(as.numeric(sub("MCMC iteration = ", "", hits)))
}

# Fixed-effect checks (internal). Stops on covariates that are constant or
# confounded with other fixed effects. Without scaling, warns about numeric
# covariates whose mean is large compared with their spread, such as birth
# year: the column is then almost a multiple of the intercept, which can
# make MCMCglmm's mixed model equations numerically singular.
check_covariates <- function(model_data, covariates, by = NULL,
                             scaled = FALSE) {
  for (v in covariates) {
    x <- model_data[[v]]
    if (length(unique(x)) < 2) {
      stop("Covariate `", v, "` has the same value in every record, so its ",
           "effect cannot be separated from the mean. Remove it.",
           call. = FALSE)
    }
  }
  if (length(c(covariates, by)) > 0) {
    d <- model_data[c(covariates, by)]
    if (!scaled) {
      num <- covariates[vapply(d[covariates], is.numeric, logical(1))]
      ratio <- vapply(num, function(v) abs(mean(d[[v]])) / stats::sd(d[[v]]),
                      numeric(1))
      risky <- num[ratio > 100]
      if (length(risky)) {
        warning("Covariate(s) ", paste0("`", risky, "`", collapse = ", "),
                " have a large mean compared with their spread, which can ",
                "make the model numerically singular. If the fit fails, use ",
                "`scale_covariates = TRUE`.", call. = FALSE)
      }
    }
    for (v in covariates) if (is.numeric(d[[v]])) d[[v]] <- as.numeric(scale(d[[v]]))
    X <- stats::model.matrix(stats::reformulate(c(by, covariates)), d)
    q <- qr(X)
    if (q$rank < ncol(X)) {
      aliased <- colnames(X)[q$pivot[seq(q$rank + 1, ncol(X))]]
      stop("The fixed effects are confounded: ",
           paste(aliased, collapse = ", "), " can be written as a ",
           "combination of the other covariates", if (!is.null(by)) " and `by`",
           ", so their effects cannot be told apart. Remove or merge some ",
           "covariates (for example, a factor level with no records, or two ",
           "columns that carry the same information).", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Rethrow an MCMCglmm error with advice (internal). Errors from the
# background process are unwrapped so the user sees MCMCglmm's own message.
mcmcglmm_error <- function(e, scaled = TRUE) {
  while (inherits(e, "callr_error") && !is.null(e$parent)) e <- e$parent
  msg <- conditionMessage(e)
  if (grepl("singular", msg, ignore.case = TRUE)) {
    stop("MCMCglmm could not fit the model: ", msg, "\n",
         "Common causes, in order:\n",
         if (!scaled) paste0(
           "* A numeric covariate with a large mean and a small spread, ",
           "such as birth year. Try `scale_covariates = TRUE`.\n"),
         "* A fixed effect with too little information: a factor level or ",
         "`by` group with very few records, or a covariate that nearly ",
         "duplicates another.\n",
         "* Very little variation in the composition: check that the parts ",
         "are the ones you meant.\n",
         "* A random effect with very few levels; drop it or use it as a ",
         "covariate instead.", call. = FALSE)
  }
  stop("MCMCglmm stopped with an error: ", msg, call. = FALSE)
}
