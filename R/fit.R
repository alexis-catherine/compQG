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
#' litter, cage or batch. They are not linked to the pedigree; for a
#' maternal *genetic* effect, use `maternal = TRUE`.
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
#' @param maternal If `TRUE`, add a maternal genetic effect: each record
#'   gets the genetic value of its dam (taken from `pedigree`) for maternal
#'   performance, with covariances between relatives from the pedigree.
#'   It is reported as `maternal`, so the summaries gain
#'   `prop_maternal_logratio[a/b]`, the share of each log-ratio's variance
#'   due to maternal genetic effects (m2), and that variance is counted in
#'   the phenotypic variance. Records whose dam is unknown get a separate,
#'   unrelated dam each. The covariance between direct and maternal
#'   genetic effects is assumed to be zero: MCMCglmm cannot estimate it for
#'   several traits at once. To separate maternal genetic from maternal
#'   environmental effects, also pass a column of dam ids in `random`, so
#'   that dams with several offspring share an environmental effect.
#' @param age Optional name of a numeric column (such as age or days in
#'   milk) for a random regression model of repeated records. The genetic
#'   values, and with `repeated = TRUE` the permanent-environment values,
#'   of each ilr coordinate then follow a curve in `age`: a Legendre
#'   polynomial of degree `age_order` (Kirkpatrick et al. 1990), and the
#'   mean curve gets the same polynomial as fixed effects. [compQG()]
#'   reports every summary at chosen ages, and `plot(type = "age")` draws
#'   them against age. Not yet available with `by` or `traits`.
#' @param age_order Degree of the Legendre polynomial: 1 (default) for
#'   straight lines, 2 for curves. Each degree adds `D - 1` coefficients
#'   per individual, so the genetic matrix has `(D - 1) * (age_order + 1)`
#'   rows: keep it low.
#' @param age_breaks Optional break points that split `age` into classes,
#'   each with its own residual matrix, such as `c(1, 3, 5)` for classes
#'   below 1, 1 to 3, 3 to 5, and 5 and above. Default: one residual matrix.
#'   Residual variance that changes with age but is forced to be equal
#'   inflates the genetic variance where the residual is truly largest.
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
#' @param by_genetic How the genetic matrix is built when `by` is used.
#'   `"full"` (default) estimates one unstructured matrix over trait x group,
#'   so each group's genetic matrix and the cross-group covariances are all
#'   free. `"shared"` splits each group's genetic values into a part shared
#'   by all groups and a group-specific deviation: the genetic matrix of
#'   group g is `G0 + G_g` and the cross-group covariance is `G0`. That
#'   needs fewer parameters when there are many responses, and keeps
#'   cross-group genetic correlations between 0 and 1. In simulations (600
#'   animals per sex, true cross-sex correlation 0.66), `"full"` estimated
#'   0.43 and `"shared"` 0.52, with narrower intervals but slightly lower
#'   coverage. Keep `"full"` in general; try `"shared"` when the
#'   cross-group correlation is the main question and you expect it to be
#'   positive.
#' @param random_structure Structure of the extra random effects in
#'   `random` and the permanent-environment effect: `"us"` (default), a
#'   full covariance matrix, or `"idv"`, one variance shared by every ilr
#'   coordinate (`V = sigma^2 I`). `"idv"` estimates a single parameter per
#'   effect, which helps for nuisance effects with few levels (batch,
#'   cage), and it does not depend on the ilr basis. It cannot be combined
#'   with `traits`, whose scale differs from the coordinates'.
#' @param prune If `TRUE`, ancestors that carry no information for the
#'   records (no phenotyped descendants linking them to others) are
#'   removed from the pedigree with [MCMCglmm::prunePed()] before fitting.
#'   The results are the same, and deep pedigrees fit faster.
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
#'   their dimensions (`dims`) in the order MCMCglmm stores them, the
#'   `inputs` (every argument, used to refit the model), the `by`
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
                            repeated = FALSE, maternal = FALSE,
                            age = NULL, age_order = 1, age_breaks = NULL,
                            basis = NULL,
                            traits = NULL, trait_family = "gaussian",
                            drop_incomplete = FALSE,
                            scale_covariates = FALSE,
                            by_genetic = c("full", "shared"),
                            random_structure = c("us", "idv"),
                            prune = FALSE,
                            prior = c("px", "iw"),
                            nitt = 13000, burnin = 3000, thin = 10,
                            progress = interactive(), verbose = FALSE, ...) {
  prior <- match.arg(prior)
  by_genetic <- match.arg(by_genetic)
  random_structure <- match.arg(random_structure)
  # Keep every input, so comp_prior_sensitivity() and comp_gelman() can
  # refit exactly the same model.
  inputs <- c(mget(setdiff(names(formals()), "..."), envir = environment()),
              list(...))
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
  if (!is.null(age)) {
    if (length(age) != 1 || !is.character(age)) {
      stop("`age` must be a single column name.", call. = FALSE)
    }
    if (!is.null(by) || length(traits)) {
      stop("Random regression (`age`) cannot yet be combined with `by` or ",
           "`traits`.", call. = FALSE)
    }
    if (!age_order %in% 1:3) {
      stop("`age_order` must be 1, 2 or 3.", call. = FALSE)
    }
    if (age %in% covariates) {
      stop("`age` already gets a polynomial mean curve; leave it out of ",
           "`covariates`.", call. = FALSE)
    }
  }
  extra <- unique(c(covariates, random, by, age))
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
    if (length(unique(a)) < age_order + 1) {
      stop("`age` needs at least ", age_order + 1, " distinct values for ",
           "`age_order = ", age_order, "`.", call. = FALSE)
    }
    age_info <- list(column = age, order = age_order, range = range(a),
                     breaks = age_breaks, counts = table(a))
    L <- legendre_basis(a, age_info)
    for (j in seq_len(age_order)) model_data[[paste0("L", j)]] <- L[, j + 1]
    if (!is.null(age_breaks)) {
      cls <- age_class(a, age_breaks)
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
           if (!is.null(age)) paste0("trait:L", seq_len(age_order)))
  fixed <- as.formula(paste0("cbind(", paste(resp_all, collapse = ", "), ") ~ ",
                             paste(rhs, collapse = " + ")))

  # Random effects. With `by` and by_genetic = "full", the genetic term
  # covers trait x group, so it is an (m * groups) square matrix. With
  # "shared", a shared m x m term plus one deviation term per group.
  shared_by <- !is.null(by) && by_genetic == "shared"
  rr <- if (!is.null(age)) {
    paste0("us(trait", paste0(" + trait:L", seq_len(age_order),
                              collapse = ""), ")")
  }
  if (!is.null(age)) {
    animal_term <- paste0(rr, ":animal")
    animal_names <- "animal"
    animal_dims <- m * (age_order + 1)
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
  if (!is.null(age) && repeated) {
    other_formula[other_terms == "permanent"] <- paste0(rr, ":permanent")
    other_dims[other_terms == "permanent"] <- m * (age_order + 1)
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
  if (!is.null(age) && repeated) structures["permanent"] <- "us"

  # Prior scale from the average coordinate variance. Using the trace keeps
  # the scale isotropic, so it does not favour any basis.
  scale <- mean(apply(Z, 2, var)) / 2
  # Non-Gaussian traits live on a latent scale with residual variance near
  # 1 (fixed at 1 for threshold traits), so their prior scale is 1.
  scale <- c(rep(scale, k), ifelse(trait_family == "gaussian", scale, 1))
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
  # relationship matrix. Unknown dams become separate phantom founders.
  ginverse <- NULL
  if (maternal) {
    dam <- as.character(ped$dam[match(as.character(model_data$animal),
                                      as.character(ped$animal))])
    unknown <- is.na(dam)
    if (all(unknown)) {
      stop("`maternal = TRUE`, but no record has a known dam in the ",
           "pedigree.", call. = FALSE)
    }
    if (any(unknown)) {
      dam[unknown] <- paste0("unknown_dam_", seq_len(sum(unknown)))
      phantom <- ped[rep(1, sum(unknown)), , drop = FALSE]
      phantom[] <- NA
      phantom$animal <- dam[unknown]
      ped <- rbind(phantom, ped)
    }
    model_data$maternal <- dam
    ginverse <- list(maternal = MCMCglmm::inverseA(ped)$Ainv)
  }

  mcmc_args <- c(
    list(fixed = fixed, random = random_formula, rcov = rcov_formula,
         family = c(rep("gaussian", k), trait_family), pedigree = ped,
         data = model_data,
         prior = comp_prior(scale, prior,
                            g_dims = c(animal_dims, other_dims),
                            r_dims = rep(m, length(units_names)), fix = fix),
         nitt = nitt, burnin = burnin, thin = thin),
    if (maternal) list(ginverse = ginverse),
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
              n_individuals = length(unique(model_data$animal)),
              inputs = inputs, call = match.call())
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

# Legendre polynomial columns for random regression (internal): age
# rescaled to [-1, 1] over the range seen in the data, then normalised
# Legendre polynomials of degree 1 to `order`. Column 1 is the constant 1,
# matching the plain `trait` term of the model.
legendre_basis <- function(a, info) {
  x <- -1 + 2 * (a - info$range[1]) / diff(info$range)
  P <- cbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2)
  norm <- sqrt((2 * (0:3) + 1) / 2)
  out <- P[, seq_len(info$order + 1), drop = FALSE]
  out[, -1] <- sweep(out[, -1, drop = FALSE], 2,
                     norm[2:(info$order + 1)], "*")
  out
}

# Residual class of each age (internal).
age_class <- function(a, breaks) {
  breaks <- sort(breaks)
  lab <- c(paste0("<", breaks[1]),
           if (length(breaks) > 1) paste0(breaks[-length(breaks)], "-",
                                          breaks[-1]),
           paste0(">=", breaks[length(breaks)]))
  factor(lab[findInterval(a, breaks) + 1], levels = lab)
}
