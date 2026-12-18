# Model fitting: builds the multivariate MCMCglmm model and keeps the basis
# and variance-component layout so the summaries can be mapped back.

#' Fit a compositional animal model
#'
#' Transforms the parts to ilr coordinates and fits a multivariate animal
#' model to them with [MCMCglmm::MCMCglmm()].
#'
#' The basic model is `cbind(z1, ..., z_{D-1}) ~ trait - 1`, with
#' `random = ~ us(trait):animal` and `rcov = ~ us(trait):units`. Each
#' option below adds terms; `vignette("model-extensions")`,
#' `vignette("repeated-measures")` and `vignette("outside-traits")` show
#' the terms and when to use them.
#'
#' The default chain is for a first look only. See
#' `vignette("priors-convergence")` for chain lengths and the priors.
#'
#' @param data Data frame with one row per record.
#' @param parts Columns of `data` holding the composition (proportions,
#'   percentages or counts). Rows are rescaled to sum to 1, with a warning
#'   giving the range of row sums. List every part, including any
#'   remainder such as water in milk. At least three parts are needed.
#'   Zeros are an error; see [comp_replace_zeros()]. Parts that are
#'   proportional to each other (the same log-ratio in every record) are an
#'   error too: merge them or keep one.
#' @param pedigree Data frame of id, dam and sire. Columns named `dam` and
#'   `sire` are found by name; otherwise the first three columns are used.
#'   Unknown parents are `0`, `""` or `NA`. Missing founders are added and
#'   the pedigree is sorted. Leave `NULL` when you give `relmat`.
#' @param relmat Instead of a pedigree: either a relationship matrix
#'   among individuals, such as a genomic relationship matrix (GRM), with
#'   the ids as row and column names; or a phylogeny (an `ape` `"phylo"`
#'   tree whose tip labels are the ids) for a phylogenetic model across
#'   species. A matrix must be positive definite; a GRM often needs a small
#'   value added to its diagonal first. A tree is scaled to a root-to-tip
#'   height of 1, so with a phylogeny `h2_*` is phylogenetic heritability,
#'   the share of variance that follows the phylogeny (Lynch 1991; Pagel's
#'   lambda). `maternal` and `prune` need a pedigree.
#' @param id Column of `data` holding the individual ids.
#' @param covariates Columns of `data` to fit as fixed effects, with one
#'   coefficient per ilr coordinate.
#' @param scale_covariates If `TRUE`, numeric covariates are centred and
#'   scaled before fitting (kept in `fit$covariate_scaling`). Use it for
#'   covariates such as birth year that make the equations singular. The
#'   summaries do not change.
#' @param random Columns of `data` to fit as extra random effects (batch,
#'   cage, litter, dam). They are not linked to the pedigree.
#' @param by Column of `data`, usually sex, splitting records into groups
#'   with their own genetic and residual matrices and means. The genetic
#'   covariances between groups are estimated too.
#' @param repeated If `TRUE`, add a permanent-environment effect
#'   (`permanent`) for individuals with several records, and report
#'   repeatabilities.
#' @param maternal If `TRUE`, add a maternal genetic effect (`maternal`)
#'   linked through the dams in `pedigree`. The direct-maternal covariance
#'   is fixed at zero. Unknown dams become unrelated founders, one per
#'   individual.
#' @param age Numeric column (age, days in milk) for a random regression
#'   model: genetic and, with `repeated = TRUE`, permanent-environment
#'   values follow Legendre polynomials in `age` (Kirkpatrick et al.
#'   1990). Not yet available with `by` or `traits`.
#' @param age_order Degree of the polynomial: 1 (lines), 2 or 3 (curves),
#'   or 0 (no change with age). Give two values, such as `c(2, 1)`, for
#'   different genetic and permanent-environment degrees.
#' @param age_bin Bin width for `age`, such as 1, 5 or 10. Ages are
#'   rounded to the nearest multiple of `age_bin` before fitting. Default:
#'   exact ages.
#' @param age_mean_order Degree of the fixed mean curve in `age`. Default:
#'   the largest of `age_order`, and at least 1.
#' @param age_breaks Break points splitting `age` into classes with their
#'   own residual matrices, such as `c(1, 3, 5)`. Default: one residual
#'   matrix.
#' @param basis ilr basis from [comp_ilr_basis()] or [comp_sbp_basis()],
#'   matched to `parts` by row name (row names that do not match the parts
#'   are an error; a basis without row names is used in the order of
#'   `parts`). Default: the pivot basis. Only the coordinate summaries
#'   depend on it.
#' @param traits Numeric columns of `data` holding other traits to fit
#'   jointly with the composition. Missing values are allowed. Gaussian
#'   traits are centred and rescaled before fitting (kept in
#'   `fit$trait_scaling`); summaries do not depend on this.
#' @param trait_family Family of each trait in `traits`: `"gaussian"`,
#'   `"poisson"` or `"threshold"` (probit). One value, or one per trait.
#'   Non-Gaussian traits are summarised on the latent scale. Threshold
#'   traits have their residual variance fixed at 1 and are placed last.
#' @param by_genetic With `by`: `"full"`, one unstructured matrix over
#'   trait x group, or `"shared"`, group genetic matrices `G0 + G_g` with
#'   cross-group covariance `G0`, which keeps cross-group correlations
#'   between 0 and 1.
#' @param random_structure Structure of the extra random effects and the
#'   permanent environment: `"us"`, a full matrix, or `"idv"`, one
#'   variance shared by all coordinates. `"idv"` is basis-free and cannot
#'   be used with `traits`.
#' @param threshold_prior `"probit"` gives threshold-trait means a normal
#'   prior with variance 1 plus the number of variance components, and
#'   keeps `alpha.V = 1` for their rows. `"same"` uses the prior of the
#'   other responses and flat fixed-effect priors.
#' @param prune If `TRUE`, drop pedigree members that carry no information
#'   ([MCMCglmm::prunePed()]). Results are unchanged.
#' @param drop_incomplete If `TRUE`, drop records with missing values or
#'   ids not in the pedigree; if `FALSE`, stop.
#' @param prior Prior on the covariance matrices, all with an isotropic
#'   scale of half the mean ilr variance: `"px"`, parameter expanded with
#'   `alpha.V = 1` and `nu = d + 1`; `"iw"`, inverse-Wishart with
#'   `nu = d`; `"px_wide"`, parameter expanded with `alpha.V = 1000` and
#'   `nu = d`. Check it with [comp_prior_check()].
#' @param nitt,burnin,thin MCMC iterations, burn-in and thinning interval.
#' @param progress Show a progress bar? Runs the chain in a background
#'   process and needs 'callr' and 'cli'. Results are the same. Off by
#'   default while knitr runs, so the bar stays out of knitted documents.
#' @param verbose Print MCMCglmm's iteration counter? Ignored with
#'   `progress = TRUE`.
#' @param ... Passed to [MCMCglmm::MCMCglmm()].
#' @return An object of class `comp_animal`: a list with the MCMCglmm fit
#'   (`model`), the `basis`, `parts`, the variance `components` and their
#'   `dims` in MCMCglmm's order, the `prior`, the `inputs` used to refit,
#'   and the `call`.
#' @references
#' Hadfield JD (2010). MCMC methods for multi-response generalized linear
#' mixed models: the MCMCglmm R package. Journal of Statistical Software
#' 33(2):1-22. \doi{10.18637/jss.v033.i02}
#'
#' Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
#' selection and evolution of growth trajectories. Genetics 124:979-993.
#' \doi{10.1093/genetics/124.4.979}
#' @seealso [compQG()] for the results, [comp_diagnostics()] and
#'   [comp_gelman()] for convergence, [comp_prior_check()] for the prior.
#' @export
#' @examples
#' # A tiny chain, so the example runs in about a second.
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_comp(ped, comp_params())
#' fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3", "p4"),
#'                        pedigree = ped, nitt = 1500, burnin = 500, thin = 5)
#' fit
#' compQG(fit, prop_method = "delta")
fit_comp_animal <- function(data, parts, pedigree = NULL, id = "animal",
                            covariates = NULL, random = NULL, by = NULL,
                            repeated = FALSE, maternal = FALSE,
                            age = NULL, age_order = 1, age_breaks = NULL,
                            age_bin = NULL, age_mean_order = NULL,
                            basis = NULL,
                            traits = NULL, trait_family = "gaussian",
                            drop_incomplete = FALSE,
                            scale_covariates = FALSE,
                            by_genetic = c("full", "shared"),
                            random_structure = c("us", "idv"),
                            threshold_prior = c("probit", "same"),
                            prune = FALSE, relmat = NULL,
                            prior = c("px", "iw", "px_wide"),
                            nitt = 13000, burnin = 3000, thin = 10,
                            progress = interactive() &&
                              !isTRUE(getOption("knitr.in.progress")),
                            verbose = FALSE, ...) {
  prior <- match.arg(prior)
  by_genetic <- match.arg(by_genetic)
  random_structure <- match.arg(random_structure)
  threshold_prior <- match.arg(threshold_prior)
  # Keep every input, so comp_prior_sensitivity() and comp_gelman() can
  # refit exactly the same model.
  inputs <- c(mget(setdiff(names(formals()), "..."), envir = environment()),
              list(...))
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  # MCMCglmm silently drops offset() terms.
  if ("offset" %in% names(list(...)) || any(grepl("offset\\(", covariates))) {
    stop("Offsets are not supported (MCMCglmm ignores them).", call. = FALSE)
  }
  check_name(by, "by")
  check_name(age, "age")
  check_name(id, "id", null_ok = FALSE)
  if (!is.null(age)) {
    if (!is.null(by) || length(traits)) {
      stop("Random regression (`age`) cannot yet be combined with `by` or ",
           "`traits`.", call. = FALSE)
    }
    if (!is.numeric(age_order) || !length(age_order) %in% 1:2 ||
        !all(age_order %in% 0:3)) {
      stop("`age_order` must be one or two of 0, 1, 2, 3.", call. = FALSE)
    }
    if (length(age_order) == 2 && !repeated) {
      stop("A second `age_order` is for the permanent-environment effect; ",
           "set `repeated = TRUE`.", call. = FALSE)
    }
    if (is.null(age_mean_order)) age_mean_order <- max(1, age_order)
    if (!age_mean_order %in% 0:3) {
      stop("`age_mean_order` must be 0, 1, 2 or 3.", call. = FALSE)
    }
    if (age %in% covariates) {
      stop("Leave `age` out of `covariates`; it gets a mean curve.",
           call. = FALSE)
    }
  }
  if (is.null(age) && (!is.null(age_breaks) ||
                       !isTRUE(all.equal(as.numeric(age_order), 1)) ||
                       !is.null(age_mean_order) || !is.null(age_bin))) {
    stop("`age_breaks`, `age_bin`, `age_order` and `age_mean_order` need ",
         "`age`.", call. = FALSE)
  }
  extra <- unique(c(covariates, random, by, age))
  if (!is.null(traits)) {
    if (!is.character(traits) || anyDuplicated(traits)) {
      stop("`traits` must be distinct column names.", call. = FALSE)
    }
    clash <- intersect(traits, c(parts, extra, id))
    if (length(clash)) {
      stop("Columns used twice: ", paste(clash, collapse = ", "), call. = FALSE)
    }
  }
  if (!id %in% names(data)) {
    stop("`data` has no id column `", id, "`; set `id`.", call. = FALSE)
  }
  missing_cols <- setdiff(c(parts, extra, traits), names(data))
  if (length(missing_cols) > 0) {
    stop("Columns not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  check_parts(parts)
  if (is.null(pedigree) == is.null(relmat)) {
    stop("Give either `pedigree` or `relmat`.", call. = FALSE)
  }
  if (!is.null(relmat)) {
    if (maternal || prune) {
      stop("`maternal` and `prune` need a pedigree, not `relmat`.",
           call. = FALSE)
    }
    rel <- check_relmat(relmat)
    ped <- NULL
    known_ids <- rel$ids
  } else {
    rel <- NULL
    ped <- check_pedigree(pedigree)
    known_ids <- ped$animal
  }
  data[[id]] <- as_id(data[[id]])

  # Records that cannot be used: missing values, or ids not in the pedigree.
  # Report them, and drop them if asked to.
  problems <- list(
    "missing values in `parts`" = !stats::complete.cases(data[parts]),
    "missing covariate, random-effect or `by` values" =
      if (length(extra)) !stats::complete.cases(data[extra]) else
        rep(FALSE, nrow(data)),
    "missing id" = is.na(data[[id]]),
    "id not in the pedigree or `relmat`" = !is.na(data[[id]]) &
      !data[[id]] %in% known_ids)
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
  check_record_count(nrow(Z))
  # A log-ratio that is the same in every record has zero variance, which
  # breaks the prior and the sampler without a clear error.
  check_logratio_variance(Y, arg = "data[parts]")
  k <- D - 1
  resp <- paste0("z", seq_len(k))

  # These names are used by the model itself, so user columns cannot have them.
  reserved <- intersect(c(extra, traits),
                        c("animal", "permanent", "trait", "units", resp,
                          "maternal", "age_class", "L1", "L2", "L3"))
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

  # Random regression on age: Legendre polynomial columns L1, L2, ...
  age_info <- NULL
  if (!is.null(age)) {
    a <- data[[age]]
    if (!is.numeric(a)) stop("`age` must be a numeric column.", call. = FALSE)
    if (!is.null(age_bin)) {
      if (!is.numeric(age_bin) || length(age_bin) != 1 || !(age_bin > 0)) {
        stop("`age_bin` must be one positive number.", call. = FALSE)
      }
      a <- round(a / age_bin) * age_bin
    }
    orders <- c(mean = age_mean_order, animal = age_order[1],
                permanent = if (repeated) age_order[length(age_order)])
    if (length(unique(a)) <= max(orders)) {
      stop("`age` needs at least ", max(orders) + 1, " distinct values for ",
           "polynomials of degree ", max(orders), ".", call. = FALSE)
    }
    age_info <- list(column = age, order = max(orders), orders = orders,
                     range = range(a), breaks = age_breaks, bin = age_bin,
                     counts = table(a))
    L <- legendre_basis(a, age_info)
    for (j in seq_len(max(orders))) model_data[[paste0("L", j)]] <- L[, j + 1]
    # Ages near the ends of the range with few records leave the ends of
    # the curves to the polynomial alone.
    span <- diff(range(a))
    ends <- c(low = mean(a <= min(a) + span / 5),
              high = mean(a >= max(a) - span / 5))
    if (any(ends < 0.05)) {
      warning("Under 5% of records in the ",
              paste(c(low = "lowest", high = "highest")[names(ends)[ends < 0.05]],
                    collapse = " and "), " fifth of the `age` range.",
              call. = FALSE)
    }
    if (!is.null(age_breaks)) {
      if (!is.numeric(age_breaks) || anyNA(age_breaks) ||
          anyDuplicated(age_breaks)) {
        stop("`age_breaks` must be distinct numbers.", call. = FALSE)
      }
      cls <- age_class(a, age_breaks)
      empty <- levels(cls)[table(cls) == 0]
      if (length(empty)) {
        stop("No records in age class(es) ", paste(empty, collapse = ", "),
             "; change `age_breaks`.", call. = FALSE)
      }
      model_data$age_class <- cls
      age_info$classes <- levels(cls)
      if (min(table(cls)) < 10 * k) {
        warning("Some classes of `age_breaks` have fewer than ", 10 * k,
                " records; their residual matrices will be poorly ",
                "estimated.", call. = FALSE)
      }
    }
  }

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
  rhs <- c(means, if (length(covariates)) paste0("trait:", covariates),
           if (!is.null(age) && age_mean_order > 0)
             paste0("trait:L", seq_len(age_mean_order)))
  fixed <- as.formula(paste0("cbind(", paste(resp_all, collapse = ", "), ") ~ ",
                             paste(rhs, collapse = " + ")))

  # Random effects. With `by` and by_genetic = "full", the genetic term
  # covers trait x group, so it is an (m * groups) square matrix. With
  # "shared", a shared m x m term plus one deviation term per group.
  shared_by <- !is.null(by) && by_genetic == "shared"
  rr <- function(order) {
    paste0("us(trait", if (order > 0) paste0(" + trait:L", seq_len(order),
                                             collapse = ""), ")")
  }
  if (!is.null(age)) {
    animal_term <- paste0(rr(age_info$orders[["animal"]]), ":animal")
    animal_names <- "animal"
    animal_dims <- m * (age_info$orders[["animal"]] + 1)
  } else if (is.null(by)) {
    animal_term <- "us(trait):animal"
    animal_names <- "animal"
    animal_dims <- m
  } else if (!shared_by) {
    animal_term <- paste0("us(trait:", by, "):animal")
    animal_names <- "animal"
    animal_dims <- m * n_groups
  } else {
    animal_term <- c("us(trait):animal", paste0(
      "us(at.level(", by, ", ", vapply(levels_by, deparse, ""),
      "):trait):animal"))
    animal_names <- c("animal", paste0("animal:", levels_by))
    animal_dims <- rep(m, 1 + n_groups)
  }
  if (maternal && "maternal" %in% c(random, names(data))) {
    stop("`maternal = TRUE` adds a term called `maternal`; rename your ",
         "column of that name.", call. = FALSE)
  }
  other_terms <- c(random, if (repeated) "permanent",
                   if (maternal) "maternal")
  if (random_structure == "idv" && length(traits)) {
    stop("`random_structure = \"idv\"` cannot be combined with `traits`: ",
         "one variance cannot suit the ilr coordinates and the traits.",
         call. = FALSE)
  }
  other_formula <- if (length(other_terms)) {
    paste0(random_structure, "(trait):", other_terms)
  }
  other_dims <- rep(if (random_structure == "idv") 1 else m,
                    length(other_terms))
  # With random regression the permanent-environment effect also follows
  # a curve in age.
  if (!is.null(age) && repeated && age_info$orders[["permanent"]] > 0) {
    other_formula[other_terms == "permanent"] <-
      paste0(rr(age_info$orders[["permanent"]]), ":permanent")
    other_dims[other_terms == "permanent"] <-
      m * (age_info$orders[["permanent"]] + 1)
  }
  random_formula <- as.formula(paste("~", paste(
    c(animal_term, other_formula), collapse = " + ")))

  # Residuals: one matrix, or one per group.
  if (!is.null(age) && !is.null(age_breaks)) {
    rcov_formula <- as.formula(paste("~", paste0(
      "us(at.level(age_class, ", vapply(age_info$classes, deparse, ""),
      "):trait):units", collapse = " + ")))
    units_names <- paste0("units:", age_info$classes)
  } else if (is.null(by)) {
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
  components <- c(animal_names, other_terms, units_names)
  dims <- c(animal_dims, ifelse(other_dims == 1, m, other_dims),
            rep(m, length(units_names)))
  names(dims) <- components
  # Number of VCV columns per component: d^2, or 1 for an idv term.
  structures <- c(rep("us", length(animal_names)),
                  rep(random_structure, length(other_terms)),
                  rep("us", length(units_names)))
  names(structures) <- components
  if (!is.null(age) && repeated && age_info$orders[["permanent"]] > 0) {
    structures["permanent"] <- "us"
  }

  # Prior scale from the average coordinate variance. Using the trace keeps
  # the scale isotropic, so it does not favour any basis.
  scale <- mean(apply(Z, 2, var)) / 2
  # Non-Gaussian traits live on a latent scale with residual variance near
  # 1 (fixed at 1 for threshold traits), so their prior scale is 1.
  scale <- c(rep(scale, k), ifelse(trait_family == "gaussian", scale, 1))
  # Threshold traits (threshold_prior = "probit"): a working-parameter
  # variance of 1 on their rows whatever the prior (this matters for
  # "px_wide"; "px" already uses 1), and a proper prior on their means
  # instead of a flat one, which can drift on the probit scale.
  is_thr <- c(rep(FALSE, k), trait_family == "threshold")
  alpha_one <- is_thr & threshold_prior == "probit"
  B_prior <- if (any(is_thr) && threshold_prior == "probit") {
    threshold_fixed_prior(fixed, model_data, resp_all, resp_all[is_thr],
                          n_terms = length(animal_names) +
                            length(other_terms) + 1, by = by)
  }
  fix <- if (any(trait_family == "threshold")) {
    k + which(trait_family == "threshold")[1]
  } else NULL

  if (prune) {
    n_before <- nrow(ped)
    ped <- MCMCglmm::prunePed(ped, keep = unique(model_data$animal))
    names(ped)[1:3] <- c("animal", "dam", "sire")
    message("Pruned the pedigree from ", n_before, " to ", nrow(ped),
            " individuals.")
  }

  # Maternal genetic effect: each record's dam, with the pedigree's
  # relationship matrix. Each individual whose dam is unknown gets one
  # phantom dam of its own, shared by all of its records.
  ginverse <- NULL
  n_phantom <- 0L
  if (maternal) {
    dam <- as.character(ped$dam[match(as.character(model_data$animal),
                                      as.character(ped$animal))])
    unknown <- is.na(dam)
    if (all(unknown)) {
      stop("`maternal = TRUE`, but no record has a known dam in the ",
           "pedigree.", call. = FALSE)
    }
    if (any(unknown)) {
      dam[unknown] <- paste0("unknown_dam_",
                             as.character(model_data$animal)[unknown])
      new_dams <- unique(dam[unknown])
      n_phantom <- length(new_dams)
      phantom <- ped[rep(1, length(new_dams)), , drop = FALSE]
      phantom[] <- NA
      phantom$animal <- new_dams
      ped <- rbind(phantom, ped)
    }
    model_data$maternal <- dam
    ginverse <- list(maternal = MCMCglmm::inverseA(ped)$Ainv)
  }

  mcmc_args <- c(
    list(fixed = fixed, random = random_formula, rcov = rcov_formula,
         family = c(rep("gaussian", k), trait_family),
         data = model_data,
         prior = comp_prior(scale, prior,
                            g_dims = c(animal_dims, other_dims),
                            r_dims = rep(m, length(units_names)), fix = fix,
                            alpha_one = alpha_one, B = B_prior),
         nitt = nitt, burnin = burnin, thin = thin),
    if (is.null(rel)) list(pedigree = ped),
    if (maternal || !is.null(rel))
      list(ginverse = c(ginverse, if (!is.null(rel)) list(animal = rel$Ainv))),
    list(...))
  # Draw the chain's seed from the session's random stream, so that
  # set.seed() before this call makes the fit reproducible whether or not
  # the chain runs in a background process for the progress bar.
  seed <- sample.int(.Machine$integer.max, 1)
  model <- run_mcmcglmm(mcmc_args, seed, scaled = scale_covariates,
                        progress = progress,
                        verbose = verbose)

  if (ncol(model$VCV) != sum(ifelse(structures == "idv", 1, dims^2))) {
    stop("Unexpected number of variance parameters in the fitted model.",
         call. = FALSE)
  }
  if (!is.null(by) && !shared_by) check_by_order(model, resp_all, by, levels_by)
  if (!is.null(age)) check_rr_order(model, resp_all, age_info$orders[["animal"]])

  out <- list(model = model, basis = basis, user_basis = user_basis,
              parts = parts, traits = traits, trait_family = trait_family,
              trait_categories = if (length(traits)) vapply(traits, function(v)
                length(unique(stats::na.omit(model_data[[v]]))), integer(1)),
              trait_scaling = trait_scaling, maternal = maternal,
              age = age_info,
              by_genetic = if (!is.null(by)) by_genetic, structures = structures,
              covariates = covariates, covariate_scaling = covariate_scaling,
              components = components, dims = dims,
              by = by, levels = levels_by,
              groups = if (is.null(by)) NULL else model_data[[by]],
              n_records = nrow(model_data),
              y = as.vector(as.matrix(model_data[resp_all])),
              n_individuals = length(unique(model_data$animal)),
              prior_spec = mcmc_args$prior, prior = prior, fix = fix,
              relationship = if (is.null(rel)) "pedigree" else rel$type,
              n_phantom_dams = if (maternal) n_phantom else NULL,
              inputs = inputs, call = match.call())
  class(out) <- "comp_animal"
  out
}

# Priors. `g_dims` and `r_dims` give the dimension of each
# random-effect and residual covariance matrix, in formula order. Every
# matrix gets the same isotropic scale.
comp_prior <- function(scale, prior = c("px", "iw", "px_wide"), g_dims,
                       r_dims, fix = NULL, alpha_one = FALSE, B = NULL) {
  prior <- match.arg(prior)
  # nu = d + 1 for "px", d otherwise.
  extra_nu <- if (prior == "px") 1 else 0
  # `scale` is one value, or one per response; with `by` the genetic matrix
  # repeats the responses once per group (trait index fastest).
  G <- lapply(g_dims, function(d) {
    g <- list(V = diag(rep_len(scale, d), d), nu = d + extra_nu)
    if (prior != "iw") {
      # `alpha_one` marks threshold-trait rows, which keep alpha.V = 1.
      a <- if (prior == "px") 1 else 1000
      a <- ifelse(rep_len(alpha_one, d), 1, a)
      g <- c(g, list(alpha.mu = rep(0, d), alpha.V = diag(a, d)))
    }
    g
  })
  names(G) <- paste0("G", seq_along(G))
  R <- lapply(r_dims, function(d) {
    rr <- list(V = diag(rep_len(scale, d), d), nu = d + extra_nu)
    if (!is.null(fix)) rr$fix <- fix
    rr
  })
  # MCMCglmm wants a single R prior as a plain list, several as R1, R2, ...
  if (length(R) == 1) R <- R[[1]] else names(R) <- paste0("R", seq_along(R))
  out <- list(G = G, R = R)
  if (!is.null(B)) out$B <- B
  out
}

# Fixed-effect prior with threshold traits: N(0, 1 + n_terms) on their
# means, flat (1e10) on everything else.
threshold_fixed_prior <- function(fixed, model_data, resp, thr, n_terms,
                                  by = NULL) {
  long <- do.call(rbind, lapply(resp, function(r) {
    d <- model_data
    d$trait <- r
    d
  }))
  long$trait <- factor(long$trait, levels = resp)
  rhs <- stats::delete.response(stats::terms(fixed))
  cn <- colnames(stats::model.matrix(rhs, long))
  # Means are "trait<x>", or "trait<x>:<by><level>" in a `by` model.
  by_cols <- if (is.null(by)) character(0) else
    paste0(by, levels(factor(model_data[[by]])))
  is_mean <- vapply(strsplit(cn, ":", fixed = TRUE), function(p) {
    p[1] %in% paste0("trait", thr) &&
      (length(p) == 1 || (length(p) == 2 && p[2] %in% by_cols))
  }, logical(1))
  V <- rep(1e10, length(cn))
  V[is_mean] <- 1 + n_terms
  list(mu = rep(0, length(cn)), V = diag(V, length(cn)))
}

# The code that splits the trait x group genetic matrix assumes the trait
# index runs fastest (z1:F, z2:F, ..., z1:M, z2:M, ...). Check that against
# MCMCglmm's own column names, so a change in MCMCglmm cannot silently
# scramble the blocks.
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

# The random regression code (age_posterior()) assumes the coefficients of
# us(trait + trait:L1 + ...) run coordinate fastest, then polynomial degree
# (z1, z2, z1:L1, z2:L1, ...). Check that against MCMCglmm's column names.
check_rr_order <- function(model, resp, order) {
  lab <- paste0("trait", resp)
  for (j in seq_len(order)) lab <- c(lab, paste0("trait", resp, ":L", j))
  expected <- paste0(rep(lab, times = length(lab)), ":",
                     rep(lab, each = length(lab)), ".animal")
  got <- colnames(model$VCV)[seq_along(expected)]
  if (!identical(got, expected)) {
    stop("MCMCglmm returned the random regression coefficients in an ",
         "unexpected order; please report this.", call. = FALSE)
  }
  invisible(TRUE)
}

# Covariance matrices of posterior draw `s`, as a named list with one
# matrix per variance component. MCMCglmm stores VCV as d^2
# columns per component, in the order of `dims`.
draw_covariances <- function(model, s, dims, structures = NULL) {
  if (is.null(structures)) structures <- rep("us", length(dims))
  ncols <- ifelse(structures == "idv", 1, dims^2)
  ends <- cumsum(ncols)
  out <- lapply(seq_along(dims), function(j) {
    d <- dims[j]
    if (structures[j] == "idv") return(diag(model$VCV[s, ends[j]], d))
    matrix(model$VCV[s, ends[j] - d^2 + seq_len(d^2)], d, d)
  })
  names(out) <- names(dims)
  out
}

# Fixed-effect design matrix of a fit. MCMCglmm stacks the
# records trait by trait: all records for z1, then all records for z2, ...
fixed_design <- function(model) as.matrix(model$X)

# Predicted mean of every record from the fixed effects of posterior draw
# `s`: an n x m matrix, one column per response (the k ilr coordinates,
# then any outside traits).
fixed_predictions <- function(model, X, k, s) {
  beta <- model$Sol[s, seq_len(ncol(X))]
  matrix(X %*% beta, ncol = k)
}

# Run MCMCglmm with `args` under `seed`. With `progress`, the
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

# Largest "MCMC iteration = N" count in MCMCglmm's printed output.
parse_iterations <- function(lines) {
  hits <- regmatches(lines, regexpr("MCMC iteration = [0-9]+", lines))
  if (length(hits) == 0) return(0)
  max(as.numeric(sub("MCMC iteration = ", "", hits)))
}

# Stop on constant or confounded covariates; without scaling, warn about
# covariates nearly collinear with the intercept.
check_covariates <- function(model_data, covariates, by = NULL,
                             scaled = FALSE) {
  for (v in covariates) {
    x <- model_data[[v]]
    if (length(unique(x)) < 2) {
      stop("Covariate `", v, "` has the same value in every record.",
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
                " have a large mean for their spread; consider ",
                "`scale_covariates = TRUE`.", call. = FALSE)
      }
    }
    for (v in covariates) if (is.numeric(d[[v]])) d[[v]] <- as.numeric(scale(d[[v]]))
    X <- stats::model.matrix(stats::reformulate(c(by, covariates)), d)
    q <- qr(X)
    if (q$rank < ncol(X)) {
      aliased <- colnames(X)[q$pivot[seq(q$rank + 1, ncol(X))]]
      stop("The fixed effects are confounded: ",
           paste(aliased, collapse = ", "), call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Rethrow an MCMCglmm error, unwrapped from the background process.
mcmcglmm_error <- function(e, scaled = TRUE) {
  while (inherits(e, "callr_error") && !is.null(e$parent)) e <- e$parent
  msg <- conditionMessage(e)
  if (grepl("singular", msg, ignore.case = TRUE)) {
    stop("MCMCglmm: ", msg,
         if (!scaled) "; try `scale_covariates = TRUE`",
         ". See vignette(\"troubleshooting\", package = \"compQG\").",
         call. = FALSE)
  }
  stop("MCMCglmm stopped with an error: ", msg, call. = FALSE)
}

# Legendre polynomial columns for random regression: age
# rescaled to [-1, 1] over the range seen in the data, then normalised
# Legendre polynomials of degree 1 to `order`. Column 1 is the constant 1,
# matching the plain `trait` term of the model.
legendre_basis <- function(a, info) {
  x <- -1 + 2 * (a - info$range[1]) / diff(info$range)
  P <- cbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2)
  norm <- sqrt((2 * (0:3) + 1) / 2)
  out <- P[, seq_len(info$order + 1), drop = FALSE]
  out * rep(c(1, norm[-1])[seq_len(info$order + 1)], each = nrow(out))
}

# Residual class of each age.
age_class <- function(a, breaks) {
  breaks <- sort(breaks)
  lab <- c(paste0("<", breaks[1]),
           if (length(breaks) > 1) paste0(breaks[-length(breaks)], "-",
                                          breaks[-1]),
           paste0(">=", breaks[length(breaks)]))
  factor(lab[findInterval(a, breaks) + 1], levels = lab)
}

# Stop unless x is NULL (when allowed) or a single column name.
check_name <- function(x, arg, null_ok = TRUE) {
  if ((is.null(x) && null_ok) || (is.character(x) && length(x) == 1)) {
    return(invisible())
  }
  stop("`", arg, "` must be a single column name.", call. = FALSE)
}
