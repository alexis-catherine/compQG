# Unusual compositions stop before MCMCglmm with a message that says what
# is wrong. These fail fast, so they need no long chain.

set.seed(11)
ped_cc <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 10)
dat_cc <- simulate_comp(ped_cc, comp_params())
parts_cc <- c("p1", "p2", "p3", "p4")
fit_tiny <- function(d, parts = parts_cc) {
  fit_comp_animal(d, parts = parts, pedigree = ped_cc,
                  nitt = 30, burnin = 10, thin = 1)
}

test_that("compositions that do not vary stop before MCMCglmm", {
  d <- dat_cc
  d[parts_cc] <- 0.25
  expect_error(fit_tiny(d), "do not vary between rows")
  d <- dat_cc
  d[parts_cc] <- 1
  expect_error(suppressWarnings(fit_tiny(d)), "do not vary between rows")
})

test_that("two proportional parts stop, naming the log-ratio", {
  d <- dat_cc
  d$p2 <- d$p1
  expect_error(suppressWarnings(fit_tiny(d)), "same in every row: p1/p2")
})

test_that("duplicated parts, two parts and too few records stop clearly", {
  expect_error(fit_tiny(dat_cc, c("p1", "p1", "p2", "p3")),
               "`parts` has duplicates: p1")
  expect_error(fit_tiny(dat_cc, c("p1", "p2")), "at least 3 parts")
  expect_error(fit_tiny(dat_cc[1, ]), "Only 1 record")
  expect_error(fit_tiny(dat_cc[1:9, ]), "at least 10")
})

test_that("infinite values and all-zero records stop with clear messages", {
  d <- dat_cc
  d$p4[1] <- Inf
  expect_error(fit_tiny(d), "infinite")
  d <- dat_cc
  d[3, parts_cc] <- 0
  expect_error(fit_tiny(d), "all zero: row 3")
})
