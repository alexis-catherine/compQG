# The numbers users read, checked against answers that do not come from the
# package: values worked out by hand, and a separate REML fit.

test_that("every variance share matches a hand-worked example", {
  # Three parts whose log amounts vary independently, so variances add up by
  # hand. In every part the four components sum to 6. The average
  # composition is 0.5, 0.3, 0.2.
  B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
  on_ilr <- function(v) t(B) %*% diag(v) %*% B
  V <- list(animal = on_ilr(c(1, 2, 3)), maternal = on_ilr(c(2, 2, 2)),
            permanent = on_ilr(c(1, 1, 1)), units = on_ilr(c(2, 1, 0)))
  mu <- drop(comp_ilr(rbind(c(a = 0.5, b = 0.3, c = 0.2)), B))
  s <- compQG:::comp_summaries(mu, V, B, prop_method = "delta")
  rows <- function(what) unname(s[paste0(what, "[", c("a/b", "a/c", "b/c"),
                                         "]")])
  # Var(log(a / b)) is the sum of the two parts' variances, 12 in all.
  expect_equal(rows("VA_logratio"), c(3, 4, 5))
  expect_equal(rows("h2_logratio"), c(3, 4, 5) / 12)
  expect_equal(rows("prop_maternal_logratio"), c(4, 4, 4) / 12)
  expect_equal(rows("prop_permanent_logratio"), c(2, 2, 2) / 12)
  # total heritability: genetic plus half the maternal variance
  expect_equal(rows("h2_total_logratio"), c(5, 6, 7) / 12)
  # repeatability: genetic, maternal and permanent
  expect_equal(rows("rep_logratio"), c(9, 10, 11) / 12)
  # VA has trace 4 and determinant 11/3; VP is 6 in every direction.
  expect_equal(s[["h2_min"]], (2 - sqrt(1 / 3)) / 6)
  expect_equal(s[["h2_max"]], (2 + sqrt(1 / 3)) / 6)
  expect_equal(s[["gmax_share"]], (2 + sqrt(1 / 3)) / 4)
  # A small change in the log amounts changes proportion a by
  # 0.5 (0.5 a - 0.3 b - 0.2 c), and likewise for b and c.
  va <- c(0.25 * 1 + 0.09 * 2 + 0.04 * 3,      # a: 0.5, -0.3, -0.2
          0.25 * 1 + 0.49 * 2 + 0.04 * 3,      # b: -0.5, 0.7, -0.2
          0.25 * 1 + 0.09 * 2 + 0.64 * 3)      # c: -0.5, -0.3, 0.8
  parts <- c("a", "b", "c")
  expect_equal(unname(s[paste0("CVA_prop[", parts, "]")]), 100 * sqrt(va))
  expect_equal(unname(s[paste0("h2_prop[", parts, "]")]),
               va / (6 * c(0.38, 0.78, 0.98)))
  expect_equal(s[["rG_prop[a/b]"]],
               (-0.25 * 1 - 0.21 * 2 + 0.04 * 3) / sqrt(va[1] * va[2]))
})

# Additive relationship matrix by the tabular method (Henderson 1976).
# Parents come before their offspring.
relationship <- function(ped) {
  n <- nrow(ped)
  dam <- match(ped$dam, ped$animal)
  sire <- match(ped$sire, ped$animal)
  A <- diag(n)
  for (i in seq_len(n)) {
    if (is.na(dam[i])) next
    older <- seq_len(i - 1)
    A[i, older] <- A[older, i] <- (A[dam[i], older] + A[sire[i], older]) / 2
    A[i, i] <- 1 + A[dam[i], sire[i]] / 2
  }
  A
}

# REML heritability of one trait with a mean and additive genetic effects.
reml_h2 <- function(y, A) {
  e <- eigen(A, symmetric = TRUE)
  y <- crossprod(e$vectors, y)
  x <- crossprod(e$vectors, rep(1, length(y)))
  minus_loglik <- function(h2) {
    v <- h2 * e$values + 1 - h2
    xx <- sum(x^2 / v)
    rss <- sum((y - x * sum(x * y / v) / xx)^2 / v)
    (length(y) - 1) * log(rss) + sum(log(v)) + log(xx)
  }
  stats::optimize(minus_loglik, c(0, 1))$minimum
}

test_that("log-ratio heritabilities match REML and the simulated truth", {
  skip_on_cran()
  set.seed(1)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 300, n_sires = 30)
  dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2),
                                        h2 = 0.5, hetero = FALSE))
  fit <- fit_comp_animal(dat, c("a", "b", "c"), ped, nitt = 6000,
                         burnin = 1000, thin = 10, progress = FALSE)
  s <- suppressWarnings(compQG(fit, prop_method = "delta", seed = 1))
  A <- relationship(ped)[match(dat$animal, ped$animal),
                         match(dat$animal, ped$animal)]
  for (lr in list(c("a", "b"), c("a", "c"), c("b", "c"))) {
    row <- s[s$parameter == paste0("h2_logratio[", lr[1], "/", lr[2], "]"), ]
    expect_lt(abs(row$estimate - reml_h2(log(dat[[lr[1]]] / dat[[lr[2]]]), A)),
              0.06)
    expect_true(row$lower < 0.5 && row$upper > 0.5)
  }
})
