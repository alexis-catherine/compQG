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

  s <- summary(fit, n_mc = 500)
  expect_s3_class(s, "summary.comp_animal")
  expect_true(all(c("h2_logratio[p1/p2]", "h2_prop[p3]", "rG_prop[p1/p3]")
                  %in% s$parameter))
  h2 <- s[grepl("^h2_", s$parameter), ]
  expect_true(all(h2$estimate > 0 & h2$estimate < 1))

  # the seed is reported, and reusing it reproduces the summary exactly
  s2 <- summary(fit, n_mc = 500, seed = attr(s, "seed"))
  expect_equal(s2$estimate, s$estimate)
  expect_output(print(s), paste0("seed ", attr(s, "seed")))
  # the user's random number stream is left untouched
  set.seed(1); a <- runif(1)
  set.seed(1); invisible(summary(fit, n_mc = 100)); b <- runif(1)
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
                         covariates = "x", nitt = 600, burnin = 100, thin = 5)

  # fixed-effect predictions line up with the records: residuals are centred
  X <- compQG:::fixed_design(fit$model)
  pred <- compQG:::fixed_predictions(fit$model, X, 2, 1)
  expect_equal(dim(pred), c(nrow(dat), 2))
  beta <- fit$model$Sol[1, ]
  expect_equal(pred[, 1], unname(beta["traitz1"] + beta["traitz1:x"] * dat$x))
  expect_equal(pred[, 2], unname(beta["traitz2"] + beta["traitz2:x"] * dat$x))

  # the mean composition used for back-transformation matches the data
  V <- compQG:::draw_covariances(fit$model, 1, fit$dims)
  set.seed(1)
  bt <- to_proportion_scale(pred, V$animal, V$units, fit$basis, n_mc = 2e4)
  expect_equal(unname(bt$mean), unname(colMeans(dat[c("p1", "p2", "p3")])),
               tolerance = 0.05)
  expect_s3_class(summary(fit, n_mc = 200), "summary.comp_animal")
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
  s <- summary(fit, n_mc = 200)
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
  s <- summary(fit, n_mc = 200)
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
