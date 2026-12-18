# Combinations of options. Fits are short: these check that the pieces fit
# together, not accuracy (see the recovery scripts for that).

small_data <- function(seed, parts = c(a = 0.5, b = 0.3, c = 0.2), n = 80) {
  set.seed(seed)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = n, n_sires = 8)
  dat <- simulate_comp(ped, comp_params(parts))
  list(ped = ped, dat = dat)
}

test_that("simulate_trait() gives the stated truths", {
  d <- small_data(20)
  dat <- simulate_trait(d$dat, d$ped, name = "bmi", h2 = 0.3, R2_genetic = 0.6,
                        logratio = "a/c", mean = 25, var = 4)
  tr <- attr(dat, "trait_truth")
  expect_equal(unname(tr["h2_trait[bmi]"]), 0.3)
  expect_equal(unname(tr["rG_logratio_trait[bmi ~ a/c]"]), sqrt(0.6))
  expect_equal(mean(dat$bmi), 25, tolerance = 0.05)
  dat <- simulate_trait(dat, d$ped, name = "n", family = "poisson")
  expect_true(all(dat$n == round(dat$n) & dat$n >= 0))
  dat <- simulate_trait(dat, d$ped, name = "sick", family = "threshold",
                        prevalence = 0.2)
  expect_true(all(dat$sick %in% 0:1))
  # truths accumulate across traits
  expect_true(all(c("h2_trait[bmi]", "h2_trait[n]", "h2_trait[sick]") %in%
                    names(attr(dat, "trait_truth"))))
  expect_error(simulate_trait(data.frame(animal = 1), d$ped), "simulate_comp")
})

test_that("threshold + poisson traits work with by and random", {
  skip_on_cran()
  d <- small_data(21)
  dat <- simulate_trait(d$dat, d$ped, name = "sick", family = "threshold")
  dat <- simulate_trait(dat, d$ped, name = "cnt", family = "poisson")
  dat$sex <- rep(c("F", "M"), length.out = nrow(dat))
  dat$batch <- sample(letters[1:6], nrow(dat), TRUE)
  fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped,
                         traits = c("sick", "cnt"),
                         trait_family = c("threshold", "poisson"),
                         by = "sex", random = "batch",
                         nitt = 300, burnin = 100, thin = 2)
  V <- fit$model$VCV
  for (g in c("F", "M")) {
    col <- grep(paste0("\"", g, "\"\\):traitsick:.*\"", g,
                       "\"\\):traitsick\\.units"), colnames(V))
    expect_length(col, 1)
    expect_true(all(V[, col] == 1))
  }
  s <- compQG(fit, n_mc = 30, prop_method = "delta")
  expect_true(all(c("F:h2_trait[sick]", "M:R2_genetic[cnt]", "rG_F_M[cnt]",
                    "F:prop_batch_logratio[a/b]") %in% s$parameter))
  d_diag <- comp_diagnostics(fit)                     # diagnostics with by
  expect_s3_class(d_diag, "comp_diagnostics")
  expect_false(any(grepl("traitsick:[^,]*traitsick\\.units", d_diag$verdict$worst)))
})

test_that("ordered threshold traits with three categories", {
  skip_on_cran()
  d <- small_data(22)
  d$dat$grade <- sample(0:2, nrow(d$dat), TRUE)
  fit <- fit_comp_animal(d$dat, c("a", "b", "c"), d$ped, traits = "grade",
                         trait_family = "threshold",
                         nitt = 300, burnin = 100, thin = 2)
  # three categories: one estimated cut-point besides the fixed one
  expect_true(!is.null(fit$model$CP))
  expect_true("h2_trait[grade]" %in% compQG(fit, n_mc = 30)$parameter)
})

test_that("repeated records with an outside trait", {
  skip_on_cran()
  d <- small_data(23)
  dat <- simulate_trait(d$dat, d$ped, name = "bmi")
  dat2 <- rbind(dat, dat)
  dat2[c("a", "b", "c")] <- comp_ilr_inv(
    comp_ilr(dat2[c("a", "b", "c")]) + matrix(rnorm(2 * nrow(dat2), 0, 0.1), ncol = 2),
    attr(comp_ilr(dat2[c("a", "b", "c")]), "basis"))
  dat2$bmi <- dat2$bmi + rnorm(nrow(dat2), 0, 0.3)
  fit <- fit_comp_animal(dat2, c("a", "b", "c"), d$ped, traits = "bmi",
                         repeated = TRUE, nitt = 300, burnin = 100, thin = 2)
  expect_equal(fit$components, c("animal", "permanent", "units"))
  expect_equal(unname(fit$dims), c(3, 3, 3))
  s <- compQG(fit, n_mc = 30)
  expect_true(all(c("h2_trait[bmi]", "prop_permanent_logratio[a/b]") %in%
                    s$parameter))
})

test_that("ten or more parts", {
  skip_on_cran()
  set.seed(24)
  props <- stats::setNames(c(0.3, 0.2, 0.1, 0.1, 0.08, 0.07, 0.05, 0.04,
                             0.03, 0.03), paste0("q", 1:10))
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 150, n_sires = 15)
  dat <- simulate_comp(ped, comp_params(props))
  fit <- fit_comp_animal(dat, names(props), ped,
                         nitt = 300, burnin = 100, thin = 2)
  expect_equal(unname(fit$dims), c(9, 9))
  s <- compQG(fit, n_mc = 30, prop_method = "delta")
  expect_equal(sum(startsWith(s$parameter, "h2_logratio[")), choose(10, 2))
  expect_equal(sum(startsWith(s$parameter, "h2_prop[")), 10)
})

test_that("scale_covariates with numeric and factor covariates", {
  skip_on_cran()
  d <- small_data(25)
  dat <- d$dat
  dat$yr <- sample(1999:2001, nrow(dat), TRUE)
  dat$herd <- factor(sample(c("h1", "h2", "h3"), nrow(dat), TRUE))
  dat <- simulate_trait(dat, d$ped, name = "bmi", mean = 25, var = 4)
  dat$bmi <- dat$bmi + 0.5 * (dat$yr - 2000) + (dat$herd == "h2")
  fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped,
                         covariates = c("yr", "herd"), scale_covariates = TRUE,
                         traits = "bmi", nitt = 600, burnin = 100, thin = 5)
  expect_equal(names(fit$covariate_scaling), "yr")    # factors left alone
  fo <- comp_diagnostics(fit)$fixed_original
  Sol <- colMeans(fit$model$Sol)
  sc <- fit$covariate_scaling$yr; ts <- fit$trait_scaling$bmi
  # prediction for a herd-h2 record in 2001, both ways
  scaled <- Sol["traitbmi"] + Sol["traitbmi:herdh2"] +
    Sol["traitbmi:yr"] * (2001 - sc["centre"]) / sc["scale"]
  get <- function(e) fo$mean[fo$effect == e]
  orig <- get("traitbmi") + get("traitbmi:herdh2") + get("traitbmi:yr") * 2001
  expect_equal(unname(orig), unname(scaled * ts["scale"] + ts["centre"]))
})

test_that("by_genetic = 'shared' gives G0 + G_g within and G0 across groups", {
  skip_on_cran()
  d <- small_data(26)
  dat <- simulate_trait(d$dat, d$ped, name = "bmi")
  dat$sex <- rep(c("F", "M"), length.out = nrow(dat))
  fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped, by = "sex",
                         by_genetic = "shared", traits = "bmi",
                         nitt = 300, burnin = 100, thin = 2)
  expect_equal(fit$components,
               c("animal", "animal:F", "animal:M", "units:F", "units:M"))
  V <- compQG:::fit_covariances(fit, fit$model, 1)
  raw <- compQG:::draw_covariances(fit$model, 1, fit$dims)
  expect_equal(dim(V$animal), c(6, 6))
  expect_equal(V$animal[1:3, 4:6], raw$animal)
  expect_equal(V$animal[4:6, 4:6], raw$animal + raw$`animal:M`)
  s <- compQG(fit, n_mc = 30, prop_method = "delta")
  rg <- s$estimate[startsWith(s$parameter, "rG_F_M[")]
  expect_true(all(rg >= 0 & rg <= 1))
  expect_true(all(c("F:h2_logratio[a/b]", "rG_F_M[bmi]") %in% s$parameter))
})

test_that("idv random effects and pedigree pruning", {
  skip_on_cran()
  d <- small_data(27)
  dat <- d$dat[d$dat$animal %in% sample(d$dat$animal, 120), ]
  dat$batch <- sample(letters[1:5], nrow(dat), TRUE)
  expect_message(
    fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped, random = "batch",
                           random_structure = "idv", prune = TRUE,
                           nitt = 300, burnin = 100, thin = 2),
    "Pruned the pedigree")
  expect_equal(unname(fit$structures), c("us", "idv", "us"))
  expect_equal(ncol(fit$model$VCV), 4 + 1 + 4)
  V <- compQG:::fit_covariances(fit, fit$model, 1)
  expect_equal(V$batch, diag(fit$model$VCV[1, 5], 2))
  s <- compQG(fit, n_mc = 30)
  expect_true("prop_batch_logratio[a/b]" %in% s$parameter)
  dat$bmi <- rnorm(nrow(dat))
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), d$ped, random = "batch",
                               random_structure = "idv", traits = "bmi"),
               "cannot be combined")
})

test_that("observed = TRUE adds QGglmm observed-scale rows", {
  skip_on_cran()
  skip_if_not_installed("QGglmm")
  d <- small_data(30)
  dat <- simulate_trait(d$dat, d$ped, name = "sick", family = "threshold",
                        prevalence = 0.3)
  dat <- simulate_trait(dat, d$ped, name = "cnt", family = "poisson",
                        mean = 1)
  dat <- simulate_trait(dat, d$ped, name = "bmi")
  fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped,
                         traits = c("bmi", "sick", "cnt"),
                         trait_family = c("gaussian", "threshold", "poisson"),
                         nitt = 600, burnin = 100, thin = 5, progress = FALSE)
  s <- compQG(fit, observed = TRUE, seed = 1, n_mc = 50)
  obs <- s[grepl("obs_trait", s$parameter), ]
  expect_setequal(obs$parameter,
                  c("h2_obs_trait[sick]", "mean_obs_trait[sick]",
                    "h2_obs_trait[cnt]", "mean_obs_trait[cnt]"))
  expect_true(all(obs$estimate > 0))
  # prevalence and mean count are on the data's scale
  expect_lt(abs(obs$estimate[obs$parameter == "mean_obs_trait[sick]"] -
                  mean(dat$sick)), 0.15)
  # observed-scale h2 is below the latent h2 for these links
  expect_lt(obs$estimate[obs$parameter == "h2_obs_trait[sick]"],
            s$estimate[s$parameter == "h2_trait[sick]"])
  expect_output(print(s), "observed scale")
  # one draw by hand: QGglmm on the latent parameters
  V <- compQG:::fit_covariances(fit, fit$model, 1)
  # responses are z1, z2, then traits ordered gaussian, poisson, threshold
  expect_equal(fit$traits, c("bmi", "cnt", "sick"))
  ix <- 2 + 3
  q <- QGglmm::QGparams(mu = fit$model$Sol[1, ix],
                        var.a = V$animal[ix, ix],
                        var.p = Reduce(`+`, V)[ix, ix] - V$units[ix, ix],
                        model = "binom1.probit", verbose = FALSE)
  p1 <- comp_posterior(fit, observed = TRUE, n_draws = 1, seed = 1, n_mc = 20)
  expect_equal(unname(p1[1, "h2_obs_trait[sick]"]), q$h2.obs)
})

test_that("observed = TRUE skips ordinal traits with a message", {
  skip_on_cran()
  skip_if_not_installed("QGglmm")
  d <- small_data(31)
  dat <- d$dat
  dat$grade <- sample(0:2, nrow(dat), TRUE)
  fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped, traits = "grade",
                         trait_family = "threshold",
                         nitt = 400, burnin = 100, thin = 5, progress = FALSE)
  expect_message(s <- compQG(fit, observed = TRUE, seed = 1, n_mc = 20),
                 "ordinal")
  expect_false(any(grepl("obs_trait", s$parameter)))
})

test_that("plots and tidy() work, with and without by", {
  skip_on_cran()
  d <- small_data(32)
  dat <- simulate_trait(d$dat, d$ped, name = "bmi")
  dat$sex <- rep(c("F", "M"), length.out = nrow(dat))
  fit <- fit_comp_animal(dat, c("a", "b", "c"), d$ped, traits = "bmi",
                         nitt = 500, burnin = 100, thin = 5, progress = FALSE)
  fitb <- fit_comp_animal(dat, c("a", "b", "c"), d$ped, by = "sex",
                          nitt = 500, burnin = 100, thin = 5, progress = FALSE)
  s <- compQG(fit, seed = 1, n_mc = 20)
  sb <- compQG(fitb, seed = 1, n_mc = 20)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_invisible(plot(s))
  plot(s, sections = c("logratio", "h2_prop", "rG_prop", "trait_prop"))
  plot(s, type = "gmax")
  plot(sb)
  plot(sb, sections = c("logratio", "cross"))
  plot(sb, type = "gmax")
  plot(s, parameters = "a/b")
  grDevices::dev.off()
  expect_gt(file.size(f), 1000)
  expect_error(plot(s, sections = "coord"), "No rows for section")

  # A device whose saved plot size ("pin") is negative, as in a small
  # RStudio plot pane: plotting must still restore the user's settings.
  grDevices::png(tempfile(fileext = ".png"), width = 600, height = 600)
  graphics::par(mar = c(1, 30, 1, 30))
  expect_lt(graphics::par("pin")[1], 0)
  expect_no_error(plot(s, sections = c("logratio", "h2_prop", "rG_prop")))
  expect_no_error(plot(s, type = "gmax"))
  expect_equal(graphics::par("mar"), c(1, 30, 1, 30))
  expect_equal(graphics::par("mfrow"), c(1, 1))
  grDevices::dev.off()

  td <- compQG:::tidy.compQG_summary(sb)
  expect_named(td, c("term", "estimate", "conf.low", "conf.high", "ess",
                     "section", "group"))
  expect_equal(nrow(td), nrow(sb))
  expect_setequal(unique(td$group), c("F", "M", NA))
  skip_if_not_installed("generics")
  td2 <- generics::tidy(fit, seed = 1, n_mc = 20)
  expect_equal(td2$estimate, s$estimate)
  expect_true("trait_h2" %in% td2$section)
})

test_that("maternal = TRUE adds a pedigree-linked maternal term", {
  skip_on_cran()
  set.seed(33)
  ped <- simulate_pedigree(n_gen = 3, n_per_gen = 80, n_sires = 8)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  dat <- simulate_comp(ped, tp, VM = 0.5 * tp$VA)
  expect_true(!is.null(attr(dat, "maternal_values")))
  expect_error(simulate_comp(ped, tp, VM = diag(3)), "2 x 2")
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, maternal = TRUE,
                         nitt = 500, burnin = 100, thin = 5, progress = FALSE)
  expect_equal(fit$components, c("animal", "maternal", "units"))
  expect_true(any(grepl("\\.maternal$", colnames(fit$model$VCV))))
  s <- compQG(fit, seed = 1, n_mc = 20)
  m2 <- s$estimate[startsWith(s$parameter, "prop_maternal_logratio[")]
  expect_length(m2, 3)
  expect_true(all(m2 > 0 & m2 < 1))
  # first-generation records have no known dam: phantom dams, no error
  expect_true(any(is.na(ped$dam)))
  dat$maternal <- 1
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), ped, maternal = TRUE,
                               nitt = 300, burnin = 100, thin = 5,
                               progress = FALSE), "rename")
})

test_that("random regression on age gives per-age summaries and plots", {
  skip_on_cran()
  set.seed(40)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  dat <- simulate_comp(ped, tp)
  dat <- dat[rep(seq_len(nrow(dat)), each = 2), ]
  dat$age <- sample(0:5, nrow(dat), TRUE)
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, age = "age",
                         repeated = TRUE, age_breaks = 3,
                         nitt = 500, burnin = 100, thin = 5, progress = FALSE)
  expect_equal(fit$components, c("animal", "permanent", "units:<3",
                                 "units:>=3"))
  expect_equal(unname(fit$dims[1:2]), c(4, 4))
  s <- compQG(fit, prop_method = "delta", ages = c(0, 5))
  expect_true(all(c("age=0:h2_logratio[a/b]", "age=5:VA_logratio[a/b]",
                    "rG_age=0_age=5[a/b]") %in% s$parameter))
  expect_equal(unname(attr(s, "ages")), c(0, 5))
  # V_A of a log-ratio at age t: Psi(t) C Psi(t)' by hand, first draw
  p1 <- comp_posterior(fit, prop_method = "delta", ages = 5, n_draws = 1)
  C <- matrix(fit$model$VCV[1, 1:16], 4)
  Psi <- kronecker(compQG:::legendre_basis(5, fit$age), diag(2))
  VA <- Psi %*% C %*% t(Psi)
  expect_equal(unname(p1[1, "age=5:VA_logratio[a/b]"]),
               compcore::variation_matrix(VA, fit$basis)[1, 2])
  expect_warning(comp_posterior(fit, prop_method = "delta", ages = 9,
                                n_draws = 2), "extrapolation")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  plot(s, type = "age")
  plot(s, type = "age", parameters = "a/b")
  plot(s, type = "partition")
  grDevices::dev.off()
  expect_gt(file.size(f), 1000)
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), ped, age = "age",
                               repeated = TRUE, by = "age"), "cannot yet")
})

test_that("partition plot for a model without groups", {
  skip_on_cran()
  d <- small_data(41)
  d$dat$batch <- sample(letters[1:5], nrow(d$dat), TRUE)
  fit <- fit_comp_animal(d$dat, c("a", "b", "c"), d$ped, random = "batch",
                         nitt = 400, burnin = 100, thin = 5, progress = FALSE)
  s <- compQG(fit, prop_method = "delta")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  plot(s, type = "partition")
  grDevices::dev.off()
  expect_gt(file.size(f), 1000)
  expect_error(plot(s, type = "age"), "random regression")
})

test_that("plot() works on a fit", {
  skip_on_cran()
  d <- small_data(42)
  fit <- fit_comp_animal(d$dat, c("a", "b", "c"), d$ped,
                         nitt = 400, burnin = 100, thin = 5, progress = FALSE)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  s <- plot(fit, seed = 1, n_mc = 20)
  plot(fit, type = "gmax", prop_method = "delta")
  plot(fit, type = "partition", prop_method = "delta")
  expect_invisible(plot(fit, type = "trace"))
  grDevices::dev.off()
  expect_s3_class(s, "compQG_summary")
  expect_gt(file.size(f), 1000)
})

test_that("maternal + repeated: one phantom dam per individual", {
  skip_on_cran()
  set.seed(50)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 6)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
  dat <- dat[rep(seq_len(nrow(dat)), each = 3), ]
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, maternal = TRUE,
                         repeated = TRUE, nitt = 300, burnin = 100, thin = 5,
                         progress = FALSE)
  # one phantom dam per founder, not one per record
  expect_equal(fit$n_phantom_dams, sum(is.na(ped$dam)))
})

test_that("comp_gelman() chains start from dispersed values", {
  skip_on_cran()
  d <- small_data(51)
  fit <- fit_comp_animal(d$dat, c("a", "b", "c"), d$ped,
                         nitt = 400, burnin = 100, thin = 5, progress = FALSE)
  set.seed(1)
  s1 <- compQG:::dispersed_start(fit)
  s2 <- compQG:::dispersed_start(fit)
  expect_named(s1, c("G", "R"))
  expect_false(isTRUE(all.equal(s1$G$G1, s2$G$G1)))
  expect_true(all(eigen(s1$G$G1)$values > 0))
  # fixed threshold residual stays at 1
  dat <- simulate_trait(d$dat, d$ped, name = "sick", family = "threshold")
  fit2 <- fit_comp_animal(dat, c("a", "b", "c"), d$ped, traits = "sick",
                          trait_family = "threshold", nitt = 400,
                          burnin = 100, thin = 5, progress = FALSE)
  st <- compQG:::dispersed_start(fit2)
  expect_equal(st$R$R1[3, 3], 1)
  expect_true(all(eigen(st$R$R1)$values > 0))
  g <- comp_gelman(fit2, chains = 2, cores = 1)
  expect_s3_class(g, "comp_gelman")
})

test_that("comp_prior_check() and the three priors", {
  skip_on_cran()
  d <- small_data(52)
  fits <- lapply(c("px", "iw", "px_wide"), function(p)
    fit_comp_animal(d$dat, c("a", "b", "c"), d$ped, prior = p,
                    nitt = 400, burnin = 100, thin = 5, progress = FALSE))
  expect_equal(fits[[1]]$prior_spec$G$G1$nu, 3)
  expect_equal(fits[[1]]$prior_spec$G$G1$alpha.V, diag(2))
  expect_null(fits[[2]]$prior_spec$G$G1$alpha.V)
  expect_equal(fits[[3]]$prior_spec$G$G1$alpha.V, diag(2) * 1000)
  pcs <- lapply(fits, comp_prior_check, n_draws = 400)
  med <- vapply(pcs, function(p)
    p$table$prior_median[p$table$parameter == "h2_logratio[a/b]"], 1)
  # the old default's implied prior sits near 1, the new one near the middle
  expect_gt(med[3], 0.9)
  expect_lt(abs(med[1] - 0.5), 0.2)
  expect_output(print(pcs[[1]]), "width_ratio")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  plot(pcs[[1]])
  grDevices::dev.off()
  expect_gt(file.size(f), 1000)
})

test_that("repeatability with repeated records", {
  skip_on_cran()
  set.seed(60)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 80, n_sires = 8)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  dat <- simulate_comp(ped, tp)
  dat <- dat[rep(seq_len(nrow(dat)), each = 2), ]
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, repeated = TRUE,
                         maternal = TRUE, nitt = 400, burnin = 100, thin = 5,
                         progress = FALSE)
  p <- suppressWarnings(comp_posterior(fit, prop_method = "delta",
                                       coords = TRUE, n_draws = 5))
  p <- as.matrix(p)
  lr <- c("a/b", "a/c", "b/c")
  # repeatability = h2 + permanent share + maternal share, draw by draw
  for (l in lr) {
    expect_equal(p[, paste0("rep_logratio[", l, "]")],
                 p[, paste0("h2_logratio[", l, "]")] +
                   p[, paste0("prop_permanent_logratio[", l, "]")] +
                   p[, paste0("prop_maternal_logratio[", l, "]")])
  }
  expect_true(all(p[, paste0("rep_prop[", c("a", "b", "c"), "]")] >=
                    p[, paste0("h2_prop[", c("a", "b", "c"), "]")] - 1e-12))
  expect_equal(sum(startsWith(colnames(p), "rep_coord[")), 2)
  s <- compQG(fit, prop_method = "delta")
  expect_output(print(s), "Repeatability")
  # no rows without repeated records
  d <- small_data(61)
  fit1 <- fit_comp_animal(d$dat, c("a", "b", "c"), d$ped, nitt = 300,
                          burnin = 100, thin = 5, progress = FALSE)
  expect_false(any(grepl("^rep_", compQG(fit1, prop_method = "delta")$parameter)))
  # random regression: repeatability at each age
  dat$age <- sample(0:4, nrow(dat), TRUE)
  fit_rr <- fit_comp_animal(dat, c("a", "b", "c"), ped, age = "age",
                            repeated = TRUE, nitt = 300, burnin = 100,
                            thin = 5, progress = FALSE)
  s_rr <- compQG(fit_rr, prop_method = "delta", ages = c(0, 4))
  expect_true(all(c("age=0:rep_logratio[a/b]", "age=4:rep_prop[c]") %in%
                    s_rr$parameter))
})
