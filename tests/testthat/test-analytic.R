# Analytic checks of the summaries, and argument checks. Tests that fit a
# model are skipped on CRAN.

lr_weights <- function(basis) {
  pr <- t(utils::combn(nrow(basis), 2))
  W <- vapply(seq_len(nrow(pr)), function(r) {
    w <- numeric(nrow(basis)); w[pr[r, 1]] <- 1; w[pr[r, 2]] <- -1; w
  }, numeric(nrow(basis)))
  crossprod(basis, W)
}

test_that("the exact map equals the best linear predictor of y from a", {
  # Stein's lemma: Cov(y, a) VA^-1 Cov(a, y) = E[J] VA E[J]'
  tp <- comp_params(c(a = 0.6, b = 0.3, c = 0.1), var_amount = 1)
  set.seed(7)
  n <- 4e5
  k <- length(tp$mu)
  A <- MASS::mvrnorm(n, rep(0, k), tp$VA)
  E <- MASS::mvrnorm(n, rep(0, k), tp$VR)
  Y <- comp_ilr_inv(sweep(A + E, 2, tp$mu, "+"), tp$basis)
  C <- cov(Y, A)
  VAy_mc <- C %*% solve(tp$VA, t(C))
  set.seed(8)
  VAy <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 4e5)$VA
  expect_equal(unname(VAy), unname(VAy_mc), tolerance = 0.03)
})

test_that("total heritability with maternal effects is (VA + VM/2) / VP", {
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  VM <- 0.4 * tp$VA
  s <- compQG:::comp_summaries(tp$mu, list(animal = tp$VA, maternal = VM,
                                           units = tp$VR),
                               tp$basis, prop_method = "delta")
  W <- lr_weights(tp$basis)
  q <- function(M) colSums(W * (M %*% W))
  expect_equal(unname(s[startsWith(names(s), "h2_total_logratio[")]),
               (q(tp$VA) + 0.5 * q(VM)) / q(tp$VA + VM + tp$VR))
  expect_equal(compQG:::summary_section("h2_total_logratio[a/b]"), "total")
})

test_that("cross-group rG of a shared model is G0 / sqrt((G0+GF)(G0+GM))", {
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  k <- 2
  G0 <- 0.6 * tp$VA
  GF <- 0.4 * tp$VA
  GM <- diag(c(0.1, 0.3))
  fit <- list(by_genetic = "shared", levels = c("F", "M"),
              dims = c(animal = k, "animal:F" = k, "animal:M" = k,
                       "units:F" = k, "units:M" = k),
              structures = rep("us", 5))
  model <- list(VCV = matrix(c(G0, GF, GM, tp$VR, tp$VR), 1))
  V <- compQG:::fit_covariances(fit, model, 1)
  rG <- compQG:::cross_group_rG(V$animal, tp$basis, c("F", "M"))
  W <- lr_weights(tp$basis)
  q <- function(M) colSums(W * (M %*% W))
  expect_equal(unname(rG), q(G0) / sqrt(q(G0 + GF) * q(G0 + GM)))
})

test_that("fixed effects go back to original units", {
  # One coordinate z1, one Gaussian trait x (scale 2, centre 10), one
  # covariate w scaled with centre 5 and scale 4.
  Sol <- cbind("traitz1" = c(1, 2), "traitx" = c(0.5, 1),
               "traitz1:w" = c(0.8, 0.4), "traitx:w" = c(0.2, 0.6))
  fit <- list(model = list(Sol = coda::mcmc(Sol)),
              covariate_scaling = list(w = c(centre = 5, scale = 4)),
              trait_scaling = list(x = c(centre = 10, scale = 2)))
  out <- compQG:::fixed_original_units(fit)
  slope_z <- Sol[, "traitz1:w"] / 4
  int_z <- Sol[, "traitz1"] - Sol[, "traitz1:w"] * 5 / 4
  slope_x <- Sol[, "traitx:w"] / 4 * 2
  int_x <- (Sol[, "traitx"] - Sol[, "traitx:w"] * 5 / 4) * 2 + 10
  expect_equal(out$mean, c(mean(int_z), mean(int_x), mean(slope_z),
                           mean(slope_x)))
  expect_equal(out$units, c("ilr scale", "trait units", "ilr scale",
                            "trait units"))
})

test_that("a covariate named like the `by` column is a slope, not a mean", {
  # by = "sex" with levels F and M; covariates whose names start with "sex"
  # must keep their slopes (a prefix test treated them as group means).
  Sol <- cbind("traitz1:sexF" = c(1, 2), "traitz1:sexM" = c(0.5, 1.5),
               "traitz1:sexratio" = c(0.8, 0.4),
               "traitz1:sex_Male_count" = c(0.2, 0.6))
  fit <- list(model = list(Sol = coda::mcmc(Sol)), by = "sex",
              levels = c("F", "M"),
              covariate_scaling = list(
                sexratio = c(centre = 50, scale = 5),
                sex_Male_count = c(centre = 3, scale = 2)))
  out <- compQG:::fixed_original_units(fit)
  adj <- Sol[, "traitz1:sexratio"] * 50 / 5 +
    Sol[, "traitz1:sex_Male_count"] * 3 / 2
  expect_equal(out$mean, c(mean(Sol[, "traitz1:sexF"] - adj),
                           mean(Sol[, "traitz1:sexM"] - adj),
                           mean(Sol[, "traitz1:sexratio"] / 5),
                           mean(Sol[, "traitz1:sex_Male_count"] / 2)))
})

test_that("split_chains() keeps chains apart", {
  x <- matrix(1:10, 10, 1, dimnames = list(NULL, "a"))
  expect_true(coda::is.mcmc.list(compQG:::split_chains(x, c(5, 5))))
  expect_false(coda::is.mcmc.list(compQG:::split_chains(x, c(4, 6))))
  expect_false(coda::is.mcmc.list(compQG:::split_chains(x, NULL)))
  expect_false(coda::is.mcmc.list(compQG:::split_chains(x, c(4, 4))))
})

test_that("pedigrees with a dam that is also a sire are refused", {
  ped <- data.frame(id = c("a", "b", "c", "d"), dam = c(NA, NA, "a", "c"),
                    sire = c(NA, NA, "b", "a"))
  expect_error(compQG:::check_pedigree(ped), "both a dam and")
  ped <- data.frame(id = c("a", "b"), dam = c(NA, "b"), sire = c(NA, NA))
  expect_error(compQG:::check_pedigree(ped), "own parent")
})

test_that("threshold means get a proper prior, slopes stay flat", {
  md <- data.frame(z1 = 1:4, z2 = 1:4, sick = c(0, 1, 0, 1),
                   w = c(1.5, 2, 3, 4), sex = c("F", "M", "F", "M"))
  fixed <- cbind(z1, z2, sick) ~ trait:sex - 1 + trait:w
  B <- compQG:::threshold_fixed_prior(fixed, md, c("z1", "z2", "sick"),
                                      "sick", n_terms = 2, by = "sex")
  v <- diag(B$V)
  expect_equal(length(v), 9)
  expect_equal(sum(v == 3), 2)          # sick:F and sick:M means
  expect_equal(sum(v == 1e10), 7)
})

test_that("simulate_comp() designs carry truths that match compQG names", {
  set.seed(4)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  long <- simulate_comp(ped, tp, n_records = 3, VPE = 0.2 * tp$VR,
                        ages = c(1, 2, 4), VA_slope = 0.5 * tp$VA)
  expect_equal(nrow(long), 3 * nrow(ped))
  expect_true(all(c("record", "age") %in% names(long)))
  tr <- attr(long, "truth")
  expect_true("age=4:VA_logratio[a/c]" %in% names(tr))
  # Genetic variance is smallest at the middle of the age range
  va <- tr[grepl("VA_logratio\\[a/b\\]", names(tr))]
  expect_true(va[2] < va[1] && va[2] < va[3])

  g <- simulate_comp(ped, groups = list(F = tp, M = tp), rG_groups = 0.5)
  expect_setequal(unique(g$group), c("F", "M"))
  expect_equal(unname(attr(g, "truth")), rep(0.5, 3))
  expect_error(simulate_trait(long, ped), "one record per individual")
  expect_error(simulate_comp(ped, tp, VPE = tp$VR), "n_records")
  expect_error(simulate_comp(ped, tp, n_records = 2, ages = 1:3), "one age")
})

test_that("age arguments are checked", {
  skip_on_cran()
  set.seed(5)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  long <- simulate_comp(ped, tp, n_records = 3, ages = 1:3,
                        VA_slope = 0.5 * tp$VA)
  expect_error(fit_comp_animal(long, c("a", "b", "c"), ped, repeated = TRUE,
                               age_breaks = 2), "need .age.")
  # The default degree is checked by value, so 1L is fine without `age`.
  one <- simulate_comp(ped, tp)
  expect_s3_class(fit_comp_animal(one, c("a", "b", "c"), ped, age_order = 1L,
                                  nitt = 30, burnin = 10, thin = 1,
                                  progress = FALSE), "comp_animal")
  expect_error(fit_comp_animal(one, c("a", "b", "c"), ped, age_order = 2,
                               progress = FALSE), "need .age.")
  expect_error(fit_comp_animal(one, c("a", "b", "c"), ped,
                               age_order = c(1, 1), progress = FALSE),
               "need .age.")
  expect_error(fit_comp_animal(long, c("a", "b", "c"), ped, repeated = TRUE,
                               age = "age", age_breaks = c(1.2, 1.5)),
               "No records in age class")
})

test_that("random regression summaries match phi(t)' K phi(t)", {
  skip_on_cran()
  set.seed(6)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  long <- simulate_comp(ped, tp, n_records = 3, ages = c(1, 2, 3),
                        VPE = 0.2 * tp$VR, VA_slope = 0.5 * tp$VA)
  fit <- suppressWarnings(fit_comp_animal(long, c("a", "b", "c"), ped,
                                          repeated = TRUE, age = "age",
                                          nitt = 300, burnin = 100, thin = 10))
  p <- comp_posterior(fit, n_draws = 1, prop_method = "delta", ages = 3,
                      seed = 1)
  V <- compQG:::draw_covariances(fit$model, 1, fit$dims, fit$structures)
  phi <- compQG:::legendre_basis(3, fit$age)
  Psi <- kronecker(phi, diag(2))
  VA_t <- Psi %*% V$animal %*% t(Psi)
  W <- lr_weights(fit$basis)
  expect_equal(unname(p[1, paste0("age=3:VA_logratio[", c("a/b", "a/c", "b/c"),
                                  "]")]),
               colSums(W * (VA_t %*% W)))
})

test_that("comp_posterior() gives the same draws for any number of cores", {
  skip_on_cran()
  skip_on_os("windows")
  set.seed(9)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, nitt = 300,
                         burnin = 100, thin = 10)
  p1 <- comp_posterior(fit, n_mc = 50, seed = 3, cores = 1)
  p2 <- comp_posterior(fit, n_mc = 50, seed = 3, cores = 2)
  expect_equal(unclass(p1), unclass(p2), ignore_attr = TRUE)
})

test_that("comp_gelman() reports its seed and its pooled fit keeps chains", {
  skip_on_cran()
  set.seed(10)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, nitt = 600,
                         burnin = 100, thin = 5)
  g <- comp_gelman(fit, chains = 2, cores = 1)
  expect_true(is.numeric(g$seed))
  expect_equal(g$pooled$chain_lengths, c(100, 100))
  d <- comp_diagnostics(g$pooled)
  expect_equal(d$n_chains, 2)
  expect_output(print(d), "from 2 chains")
})

test_that("mixed degrees, binned ages and comp_age_models() work", {
  skip_on_cran()
  set.seed(7)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  long <- simulate_comp(ped, tp, n_records = 3, ages = 1:3,
                        VA_slope = 0.5 * tp$VA)
  expect_error(fit_comp_animal(long, c("a", "b", "c"), ped, age = "age",
                               age_order = c(1, 0)), "repeated = TRUE")
  expect_error(fit_comp_animal(long, c("a", "b", "c"), ped, age = "age",
                               age_order = 4), "one or two of")
  long$age_days <- long$age * 365 + sample(-20:20, nrow(long), TRUE)
  fit <- suppressWarnings(fit_comp_animal(
    long, c("a", "b", "c"), ped, repeated = TRUE, age = "age_days",
    age_bin = 365, age_order = c(2, 0), nitt = 300, burnin = 100, thin = 10,
    progress = FALSE))
  expect_equal(names(fit$age$counts), c("365", "730", "1095"))
  expect_equal(unname(fit$dims[c("animal", "permanent")]), c(6, 2))
  expect_equal(fit$age$orders[["mean"]], 2)
  p <- comp_posterior(fit, n_draws = 1, prop_method = "delta", ages = 730,
                      seed = 1)
  V <- compQG:::draw_covariances(fit$model, 1, fit$dims, fit$structures)
  Psi <- kronecker(compQG:::legendre_basis(730, fit$age), diag(2))
  W <- lr_weights(fit$basis)
  expect_equal(unname(p[1, "age_days=730:VA_logratio[a/b]"]),
               colSums(W * ((Psi %*% V$animal %*% t(Psi)) %*% W))[1])

  cmp <- suppressWarnings(comp_age_models(fit, orders = 0:1,
                                          permanent_orders = 0,
                                          seed = 1))
  expect_s3_class(cmp, "comp_age_models")
  expect_equal(nrow(cmp$table), 2)
  expect_equal(cmp$table$dDIC[1], 0)
  expect_equal(cmp$mean_order, 2)
  expect_identical(cmp$best, cmp$fits[[1]])
  expect_equal(cmp$best$age$bin, 365)
  expect_output(print(cmp), "ranked by DIC")
})

test_that("marginal deviance matches the dense multivariate normal", {
  skip_on_cran()
  set.seed(8)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 30, n_sires = 4)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  long <- simulate_comp(ped, tp, n_records = 3, ages = 1:3,
                        VA_slope = 0.5 * tp$VA)
  long$batch <- sample(letters[1:4], nrow(long), TRUE)
  fit <- suppressWarnings(fit_comp_animal(
    long[sample(nrow(long)), ], c("a", "b", "c"), ped, repeated = TRUE,
    age = "age", age_breaks = 2, random = "batch", nitt = 300, burnin = 100,
    thin = 10, progress = FALSE, pl = TRUE))
  m <- fit$model
  expect_equal(unname(m$Liab[1, ]), fit$y)
  parts <- compQG:::marginal_parts(fit)
  V <- compQG:::draw_covariances(m, 3, fit$dims, fit$structures)
  b <- m$Sol[3, seq_len(ncol(m$X))]
  G <- as.matrix(Matrix::bdiag(lapply(seq_len(parts$n_terms), function(j) {
    kronecker(V[[j]], as.matrix(solve(parts$Ainv[[j]])))
  })))
  S <- as.matrix(Matrix::bdiag(lapply(seq_along(parts$rnrl), function(j) {
    kronecker(V[[parts$n_terms + j]], diag(parts$rnrl[j]))
  })))
  Z <- as.matrix(m$Z)
  ZR <- as.matrix(m$ZR)
  Vy <- Z %*% G %*% t(Z) + ZR %*% S %*% t(ZR)
  r <- fit$y - as.numeric(as.matrix(m$X) %*% b)
  dense <- length(r) * log(2 * pi) + as.numeric(determinant(Vy)$modulus) +
    sum(r * solve(Vy, r))
  expect_equal(compQG:::marginal_deviance(parts, b, V), dense)
})
