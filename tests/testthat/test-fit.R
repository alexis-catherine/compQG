# Model fitting is slow, so this test is skipped on CRAN's machines.
test_that("fit_comp_animal() runs and summarises", {
  skip_on_cran()
  set.seed(4)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 5)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2)))
  fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3"), pedigree = ped,
                         nitt = 600, burnin = 100, thin = 5)
  expect_s3_class(fit, "comp_animal")
  expect_output(print(fit), "Compositional animal model")

  s <- compQG(fit, n_mc = 500)
  expect_s3_class(s, "compQG_summary")
  expect_true(all(c("h2_logratio[p1/p2]", "h2_prop[p3]", "rG_prop[p1/p3]")
                  %in% s$parameter))
  h2 <- s[grepl("^h2_", s$parameter), ]
  expect_true(all(h2$estimate > 0 & h2$estimate < 1))

  # the seed is reported, and reusing it reproduces the summary exactly
  s2 <- compQG(fit, n_mc = 500, seed = attr(s, "seed"))
  expect_equal(s2$estimate, s$estimate)
  expect_output(print(s), paste0("seed: ", attr(s, "seed")))
  # rows are printed in sections, each with a short explanation
  expect_output(print(s), "Range of h2")
  expect_output(print(s), "unit sum")
  expect_equal(compQG:::summary_section(c("h2_min", "gmax[p1]",
    "h2_logratio[p1/p2]", "h2_logratio[p1+p2/p3]", "rG_F_M[p1/p2]",
    "rG_coord[a / b ~ c / d]", "prop_batch_logratio[p1/p2]")),
    c("range", "gmax", "logratio", "user_logratio", "cross", "coord",
      "other"))
  # summary() is MCMCglmm's own summary, plus a key to the coordinates
  sm <- summary(fit)
  expect_s3_class(sm, "summary.MCMCglmm")
  expect_output(print(sm), "G-structure")
  expect_output(print(sm), "z1 = p1 / p2\\+p3")
  expect_false(any(grepl("G-structure", capture.output(print(s)))))
  # the user's random number stream is left untouched
  set.seed(1); a <- runif(1)
  set.seed(1); invisible(compQG(fit, n_mc = 100)); b <- runif(1)
  expect_equal(a, b)

  expect_error(fit_comp_animal(dat, parts = c("p1", "nope"), pedigree = ped),
               "not found")
})

test_that("covariates: proportion-scale summaries average over the data", {
  skip_on_cran()
  set.seed(5)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 5)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2), var_amount = 0.05))
  # a covariate with a large effect, coded far from zero, so the intercept
  # is a composition nobody in the data has
  dat$x <- rep(c(10, 11), length.out = nrow(dat))
  Z <- comp_ilr(dat[c("p1", "p2", "p3")])
  Z[, 1] <- Z[, 1] + 2 * (dat$x - 10.5)
  dat[c("p1", "p2", "p3")] <- comp_ilr_inv(Z)
  fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3"), pedigree = ped,
                         covariates = "x", scale_covariates = TRUE,
                         nitt = 600, burnin = 100, thin = 5)

  # fixed-effect predictions line up with the records: residuals are centred
  X <- compQG:::fixed_design(fit$model)
  pred <- compQG:::fixed_predictions(fit$model, X, 2, 1)
  expect_equal(dim(pred), c(nrow(dat), 2))
  beta <- fit$model$Sol[1, ]
  # x was centred and scaled before fitting
  sc <- fit$covariate_scaling$x
  expect_equal(unname(sc), c(mean(dat$x), sd(dat$x)))
  xs <- (dat$x - sc["centre"]) / sc["scale"]
  expect_equal(pred[, 1], unname(beta["traitz1"] + beta["traitz1:x"] * xs))
  expect_equal(pred[, 2], unname(beta["traitz2"] + beta["traitz2:x"] * xs))

  # the mean composition used for back-transformation matches the data
  V <- compQG:::draw_covariances(fit$model, 1, fit$dims)
  set.seed(1)
  bt <- comp_to_proportion(pred, V$animal, V$units, fit$basis, n_mc = 2e4)
  expect_equal(unname(bt$mean), unname(colMeans(dat[c("p1", "p2", "p3")])),
               tolerance = 0.05)
  s <- compQG(fit, n_mc = 200)
  expect_s3_class(s, "compQG_summary")
  # share of variance explained by the covariate, and the exact link
  # between the two fixed_variance conventions
  expect_true("R2_fixed_logratio[p1/p2]" %in% s$parameter)
  expect_output(print(s), "Covariates explain")
  post_ex <- comp_posterior(fit, prop_method = "delta", seed = 1)
  post_in <- comp_posterior(fit, prop_method = "delta", seed = 1,
                            fixed_variance = "include")
  cols <- paste0("[", c("p1/p2", "p1/p3", "p2/p3"), "]")
  expect_equal(unname(post_in[, paste0("h2_logratio", cols)]),
               unname(post_ex[, paste0("h2_logratio", cols)] *
                        (1 - post_ex[, paste0("R2_fixed_logratio", cols)])))
  # x has a large effect on z1 here, so the share is clearly above zero
  expect_gt(median(post_ex[, "R2_fixed_logratio[p1/p2]"]), 0.2)
})

test_that("extra random effects and repeated records are supported", {
  skip_on_cran()
  set.seed(6)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 5)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2)))
  dat$batch <- sample(paste0("b", 1:8), nrow(dat), replace = TRUE)
  fit <- fit_comp_animal(dat, parts = c("p1", "p2", "p3"), pedigree = ped,
                         random = "batch", nitt = 600, burnin = 100, thin = 5)
  expect_equal(fit$components, c("animal", "batch", "units"))
  s <- compQG(fit, n_mc = 200)
  expect_true("prop_batch_logratio[p1/p2]" %in% s$parameter)
  # shares of variance cannot add to more than 1
  h2 <- s$estimate[s$parameter == "h2_logratio[p1/p2]"]
  pb <- s$estimate[s$parameter == "prop_batch_logratio[p1/p2]"]
  expect_true(h2 > 0 && pb > 0 && h2 + pb < 1)

  # two records per individual
  dat2 <- rbind(dat, dat)
  expect_error(fit_comp_animal(dat2, parts = c("p1", "p2", "p3"),
                               pedigree = ped), "repeated = TRUE")
  fit2 <- fit_comp_animal(dat2, parts = c("p1", "p2", "p3"), pedigree = ped,
                          repeated = TRUE, nitt = 600, burnin = 100, thin = 5)
  expect_equal(fit2$components, c("animal", "permanent", "units"))
  expect_equal(fit2$n_records, 2 * fit2$n_individuals)
  expect_error(fit_comp_animal(dat, parts = c("p1", "p2", "p3"), pedigree = ped,
                               repeated = TRUE), "single record")
})

test_that("offsets are refused rather than silently dropped", {
  ped <- simulate_pedigree(n_gen = 1, n_per_gen = 40, n_sires = 4)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2)))
  dat$depth <- 1000
  expect_error(fit_comp_animal(dat, c("p1", "p2", "p3"), ped,
                               covariates = "offset(depth)"), "Offsets")
  expect_error(fit_comp_animal(dat, c("p1", "p2", "p3"), ped,
                               offset = dat$depth), "Offsets")
})

test_that("`by` fits group-specific matrices and cross-group correlations", {
  skip_on_cran()
  set.seed(7)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2)))
  dat$sex <- rep(c("F", "M"), length.out = nrow(dat))
  parts <- c("p1", "p2", "p3")
  fit <- fit_comp_animal(dat, parts, ped, by = "sex",
                         nitt = 600, burnin = 100, thin = 5)
  expect_equal(fit$components, c("animal", "units:F", "units:M"))
  expect_equal(unname(fit$dims), c(4, 2, 2))
  expect_output(print(fit), "Groups \\(sex\\): F \\(120\\), M \\(120\\)")
  s <- compQG(fit, n_mc = 200)
  expect_true(all(c("F:h2_logratio[p1/p2]", "M:h2_prop[p3]",
                    "rG_F_M[p1/p2]") %in% s$parameter))
  rg <- s$estimate[grepl("^rG_F_M", s$parameter)]
  expect_length(rg, 3)
  expect_true(all(abs(rg) <= 1))

  # cross-group rG equals 1 when both groups share one genetic matrix
  tp <- comp_params(c(0.5, 0.3, 0.2))
  G <- kronecker(matrix(1, 2, 2), tp$VA)
  expect_equal(unname(compQG:::cross_group_rG(G, tp$basis, c("F", "M"))),
               rep(1, 3))

  # default is no grouping, and bad input is refused
  expect_null(fit_comp_animal(dat, parts, ped, nitt = 300, burnin = 100,
                              thin = 5)$by)
  expect_error(fit_comp_animal(dat, parts, ped, by = c("sex", "x")),
               "single column")
  expect_error(fit_comp_animal(dat, parts, ped, by = "sex",
                               covariates = "sex"), "cannot also be")
})

test_that("the progress bar gives the same fit as running in-process", {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if_not_installed("cli")
  set.seed(8)
  ped <- simulate_pedigree(n_gen = 1, n_per_gen = 60, n_sires = 6)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2)))
  parts <- c("p1", "p2", "p3")
  set.seed(11)
  a <- fit_comp_animal(dat, parts, ped, nitt = 2000, burnin = 500, thin = 5,
                       progress = FALSE)
  set.seed(11)
  b <- fit_comp_animal(dat, parts, ped, nitt = 2000, burnin = 500, thin = 5,
                       progress = TRUE)
  expect_equal(unclass(a$model$VCV), unclass(b$model$VCV))
  expect_equal(unclass(a$model$Sol), unclass(b$model$Sol))
})

test_that("iteration counts are read from MCMCglmm's output", {
  expect_equal(compQG:::parse_iterations(c("", "  MCMC iteration = 0",
                                           "  MCMC iteration = 3000")), 3000)
  expect_equal(compQG:::parse_iterations(character(0)), 0)
})

test_that("coords = TRUE reports coordinate h2 for a chosen basis", {
  skip_on_cran()
  set.seed(9)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  dat <- simulate_comp(ped, comp_params(c(0.5, 0.3, 0.2)))
  parts <- c("p1", "p2", "p3")
  # rows deliberately not in the order of `parts`
  partition <- cbind(c(p3 = 1, p1 = -1, p2 = -1), c(0, 1, -1))
  B <- comp_sbp_basis(partition)
  set.seed(2)
  fit <- fit_comp_animal(dat, parts, ped, basis = B,
                         nitt = 600, burnin = 100, thin = 5)
  expect_true(fit$user_basis)
  expect_equal(rownames(fit$basis), parts)
  expect_no_warning(s <- compQG(fit, n_mc = 100, seed = 1, coords = TRUE))
  expect_true(all(c("h2_coord[p3 / p1+p2]", "h2_coord[p1 / p2]")
                  %in% s$parameter))
  expect_true("rG_coord[p3 / p1+p2 ~ p1 / p2]" %in% s$parameter)
  h <- s$estimate[grepl("^h2_coord", s$parameter)]
  expect_true(all(h > 0 & h < 1))
  # off by default, and the other rows are unchanged by asking for it
  s0 <- compQG(fit, n_mc = 100, seed = 1)
  expect_false(any(grepl("^h2_coord", s0$parameter)))
  expect_equal(s0$estimate, s$estimate[match(s0$parameter, s$parameter)])

  # default basis: a warning
  fit_d <- fit_comp_animal(dat, parts, ped, nitt = 600, burnin = 100, thin = 5)
  expect_false(fit_d$user_basis)
  expect_warning(compQG(fit_d, n_mc = 100, coords = TRUE), "pivot basis")

  # with `by`, one set per group
  dat$sex <- rep(c("F", "M"), length.out = nrow(dat))
  fit_s <- fit_comp_animal(dat, parts, ped, basis = B, by = "sex",
                           nitt = 600, burnin = 100, thin = 5)
  s_s <- compQG(fit_s, n_mc = 100, coords = TRUE)
  expect_true(all(c("F:h2_coord[p1 / p2]", "M:h2_coord[p3 / p1+p2]")
                  %in% s_s$parameter))

  # named log-ratios work with any basis, and with `by`
  s_l <- compQG(fit_d, n_mc = 100, logratios = c("p1/p3", "p2/p3"))
  expect_true("rG_logratio[p1/p3 ~ p2/p3]" %in% s_l$parameter)
  s_ls <- compQG(fit_s, n_mc = 100, logratios = c("p1/p3", "p1+p2/p3"))
  expect_true(all(c("F:rG_logratio[p1/p3 ~ p1+p2/p3]",
                    "M:h2_logratio[p1+p2/p3]") %in% s_ls$parameter))
})

test_that("birth-year-like covariates fit, and bad data gets clear errors", {
  skip_on_cran()
  set.seed(12)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(c(0.05, 0.05, 0.9), var_amount = 0.01))
  parts <- c("p1", "p2", "p3")
  dat[parts] <- 100 * dat[parts]
  dat$birth_year <- 1999 + runif(nrow(dat), 0, 0.2)
  expect_message(
    fit <- fit_comp_animal(dat, parts, ped, covariates = "birth_year",
                           scale_covariates = TRUE,
                           nitt = 300, burnin = 100, thin = 2),
    "read as percentages")
  expect_s3_class(fit, "comp_animal")
  expect_named(fit$covariate_scaling, "birth_year")
  # unscaled by default, with a warning that suggests scaling
  expect_warning(
    fit_u <- try(suppressMessages(
      fit_comp_animal(dat, parts, ped, covariates = "birth_year",
                      nitt = 300, burnin = 100, thin = 2)), silent = TRUE),
    "scale_covariates = TRUE")
  if (!inherits(fit_u, "try-error")) expect_null(fit_u$covariate_scaling)

  # constant and confounded covariates
  dat$one <- 1
  expect_error(fit_comp_animal(dat, parts, ped, covariates = "one"),
               "same value in every record")
  dat$by2 <- 2 * dat$birth_year
  expect_error(fit_comp_animal(dat, parts, ped,
                               covariates = c("birth_year", "by2"),
                               scale_covariates = TRUE),
               "confounded")

  # id column with another name
  names(dat)[names(dat) == "animal"] <- "id"
  expect_error(fit_comp_animal(dat, parts, ped), 'set .id.')
  names(dat)[names(dat) == "id"] <- "animal"

  # incomplete records: error with counts, or dropped on request
  dat2 <- rbind(dat, dat[1:2, ])
  dat2$animal[nrow(dat2)] <- "not_in_ped"
  dat2 <- dat2[-1, ]   # keep one record per individual
  dat2$p1[2] <- NA
  expect_error(fit_comp_animal(dat2, parts, ped),
               "1 with missing values in `parts`; 1 with id not in")
  expect_message(
    fit2 <- fit_comp_animal(dat2, parts, ped, drop_incomplete = TRUE,
                            nitt = 300, burnin = 100, thin = 2),
    "Dropped 2 of")
  expect_equal(fit2$n_records, nrow(dat2) - 2)

  # MCMCglmm errors come through without the background-process wrapper
  e <- tryCatch(stop(structure(class = c("callr_status_error", "callr_error",
                                         "error", "condition"),
    list(message = "in callr subprocess",
         parent = simpleError("Mixed model equations singular")))),
    error = function(e) e)
  expect_error(compQG:::mcmcglmm_error(e), "singular")
  expect_error(compQG:::mcmcglmm_error(e, scaled = FALSE),
               "scale_covariates = TRUE")
})

test_that("pedigrees are tidied: named columns, 0 codes, founders, order", {
  ped <- data.frame(Ind = c("c", "d", "e"), Sire = c("b", "b", "d"),
                    Dam = c("a", "0", "c"))
  expect_message(p <- compQG:::check_pedigree(ped), "2 parent")
  expect_equal(names(p), c("animal", "dam", "sire"))
  expect_equal(p$dam[p$animal == "e"], "c")
  expect_equal(p$sire[p$animal == "e"], "d")
  expect_true(is.na(p$dam[p$animal == "d"]))
  # parents before offspring
  expect_true(all(match(c(p$dam, p$sire), p$animal) < seq_len(nrow(p)) |
                  is.na(c(p$dam, p$sire))))
  # MCMCglmm accepts it
  expect_silent(MCMCglmm::inverseA(p))
  loop <- data.frame(animal = c("a", "b"), dam = c("b", "a"), sire = NA)
  expect_error(compQG:::check_pedigree(loop), "loop")
})

test_that("outside traits are fitted jointly with the composition", {
  skip_on_cran()
  set.seed(14)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  parts <- c("a", "b", "c")
  dat$bmi <- 25 + rnorm(nrow(dat), 0, 3)
  dat$bmi[1:5] <- NA                            # missing trait values are fine
  fit <- fit_comp_animal(dat, parts, ped, traits = "bmi",
                         nitt = 300, burnin = 100, thin = 2)
  expect_equal(fit$traits, "bmi")
  expect_equal(unname(fit$dims), c(3, 3))
  expect_equal(unname(fit$trait_scaling$bmi["centre"]),
               mean(dat$bmi, na.rm = TRUE))
  expect_output(print(fit), "Outside traits")
  s <- compQG(fit, n_mc = 100)
  expect_true(all(c("h2_trait[bmi]", "R2_genetic[bmi]", "rG_prop_trait[bmi ~ a]",
                    "rG_logratio_trait[bmi ~ a/b]", "h2_prop[a]")
                  %in% s$parameter))
  expect_output(print(s), "explained by the composition")
  expect_output(print(summary(fit)), "Outside traits.*`bmi`")

  # with by: per-group trait summaries and a cross-group rG for the trait
  dat$sex <- rep(c("F", "M"), length.out = nrow(dat))
  fit_s <- fit_comp_animal(dat, parts, ped, traits = "bmi", by = "sex",
                           nitt = 300, burnin = 100, thin = 2)
  s_s <- compQG(fit_s, n_mc = 50, prop_method = "delta")
  expect_true(all(c("F:h2_trait[bmi]", "M:R2_genetic[bmi]", "rG_F_M[bmi]",
                    "rG_F_M[a/b]") %in% s_s$parameter))

  dat$txt <- "x"
  expect_error(fit_comp_animal(dat, parts, ped, traits = "txt"), "numeric")
  expect_error(fit_comp_animal(dat, parts, ped, traits = "a"), "used twice")
})

test_that("non-Gaussian outside traits: poisson and threshold", {
  skip_on_cran()
  set.seed(15)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  parts <- c("a", "b", "c")
  dat$cnt <- rpois(nrow(dat), 3)
  dat$sick <- rbinom(nrow(dat), 1, 0.3) == 1          # logical is fine
  dat$bmi <- rnorm(nrow(dat), 25, 3)
  # given in any order; fitted as gaussian, poisson, threshold
  fit <- fit_comp_animal(dat, parts, ped, traits = c("sick", "cnt", "bmi"),
                         trait_family = c("threshold", "poisson", "gaussian"),
                         nitt = 300, burnin = 100, thin = 2)
  expect_equal(fit$traits, c("bmi", "cnt", "sick"))
  expect_equal(fit$trait_family, c("gaussian", "poisson", "threshold"))
  expect_equal(names(fit$trait_scaling), "bmi")
  # the threshold trait's residual variance is fixed at 1
  expect_true(all(fit$model$VCV[, "traitsick:traitsick.units"] == 1))
  s <- compQG(fit, n_mc = 50, prop_method = "delta")
  expect_true(all(c("h2_trait[cnt]", "h2_trait[sick]", "R2_genetic[sick]",
                    "rG_traits[cnt ~ sick]") %in% s$parameter))
  expect_output(print(s), "Latent scale")

  expect_error(fit_comp_animal(dat, parts, ped, traits = "bmi",
                               trait_family = "poisson"), "whole")
  expect_error(fit_comp_animal(dat, parts, ped, traits = "bmi",
                               trait_family = "binomial"), "must be one of")
  expect_error(fit_comp_animal(dat, parts, ped, traits = "bmi",
                               trait_family = "threshold"), "binary or ordered")
})

test_that("comp_diagnostics() reports a verdict, files and original units", {
  skip_on_cran()
  set.seed(16)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  parts <- c("a", "b", "c")
  dat$yr <- sample(1999:2001, nrow(dat), TRUE)
  dat$bmi <- 25 + 0.5 * (dat$yr - 2000) + rnorm(nrow(dat))
  fit <- fit_comp_animal(dat, parts, ped, covariates = "yr",
                         scale_covariates = TRUE, traits = "bmi",
                         nitt = 600, burnin = 100, thin = 5)
  prefix <- file.path(tempdir(), "diag", "m1")
  expect_message(d <- comp_diagnostics(fit, file = prefix), "Wrote")
  expect_true(file.exists(paste0(prefix, "_diagnostics.txt")))
  expect_true(file.exists(paste0(prefix, "_traces.pdf")))
  expect_equal(grDevices::dev.cur()[[1]], 1)          # no device left open
  expect_s3_class(d, "comp_diagnostics")
  expect_equal(nrow(d$verdict), 3)
  expect_output(print(d), "Smallest effective sample size")
  expect_output(print(d), "Fixed effects in original units")

  # back-transformed fixed effects give the same predictions in raw units
  fo <- d$fixed_original
  Sol <- colMeans(fit$model$Sol)
  sc <- fit$covariate_scaling$yr; ts <- fit$trait_scaling$bmi
  x <- 2001
  pred_scaled <- Sol["traitbmi"] + Sol["traitbmi:yr"] *
    (x - sc["centre"]) / sc["scale"]
  pred_orig <- fo$mean[fo$effect == "traitbmi"] +
    fo$mean[fo$effect == "traitbmi:yr"] * x
  expect_equal(unname(pred_orig), unname(pred_scaled * ts["scale"] + ts["centre"]))
  expect_equal(fo$mean[fo$effect == "traitbmi:yr"], 0.5, tolerance = 0.3)

  # plain MCMCglmm models work too
  expect_s3_class(comp_diagnostics(fit$model), "comp_diagnostics")
  expect_error(comp_diagnostics(1), "MCMCglmm")
})

test_that("prior sensitivity and Gelman-Rubin helpers refit the same model", {
  skip_on_cran()
  set.seed(17)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  dat$x <- rnorm(nrow(dat))
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, covariates = "x",
                         nitt = 600, burnin = 100, thin = 5)
  expect_equal(fit$inputs$prior, "px")
  expect_equal(fit$inputs$covariates, "x")

  set.seed(1); a <- runif(1)
  set.seed(1)
  ps <- comp_prior_sensitivity(fit, n_mc = 50)
  b <- runif(1)
  expect_equal(a, b)                            # user's RNG untouched
  expect_equal(ps$priors, c("px", "iw"))
  expect_equal(ps$refit$inputs$prior, "iw")
  expect_true(all(c("px", "iw", "shift", "shift_rel", "flag") %in%
                    names(ps$table)))
  expect_equal(ps$table$shift, ps$table$iw - ps$table$px)
  expect_output(print(ps), "Prior sensitivity")

  g <- comp_gelman(fit, chains = 3, cores = 2)
  expect_length(g$fits, 3)
  expect_equal(nrow(g$pooled$model$Sol), 3 * nrow(fit$model$Sol))
  expect_true(all(c("model", "summary") %in% g$psrf$level))
  expect_true("h2_logratio[a/b]" %in% g$psrf$parameter)
  expect_true(all(g$psrf$psrf > 0.9, na.rm = TRUE))
  expect_output(print(g), "Gelman-Rubin")
  # different seeds: the chains are not copies
  expect_false(isTRUE(all.equal(g$fits[[2]]$model$VCV, g$fits[[3]]$model$VCV)))
  expect_s3_class(compQG(g$pooled, n_mc = 50), "compQG_summary")
  expect_error(comp_gelman(fit, chains = 1), "at least 2")
})

test_that("basis row names that do not match the parts stop the fit", {
  partition <- cbind(c(1, 1, -1), c(1, -1, 0))
  rownames(partition) <- c("Neut", "mono", "eos")
  B <- comp_sbp_basis(partition)
  dat <- data.frame(animal = c("1", "2"), x = c(0.5, 0.2), y = c(0.3, 0.2),
                    z = c(0.2, 0.6))
  ped <- data.frame(animal = c("1", "2"), dam = NA, sire = NA)
  expect_error(fit_comp_animal(dat, parts = c("x", "y", "z"), pedigree = ped,
                               basis = B, progress = FALSE),
               "Basis row names do not match the parts")
})
