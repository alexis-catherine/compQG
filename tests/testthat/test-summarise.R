test_that("proportion-scale h2 and rG do not depend on the basis", {
  tp <- comp_params(c(0.5, 0.3, 0.15, 0.05), structure = "pleio")
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  basis2 <- comp_ilr_basis(4, rotation = Q)
  a <- to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  b <- to_proportion_scale(drop(t(Q) %*% tp$mu), t(Q) %*% tp$VA %*% Q,
                           t(Q) %*% tp$VR %*% Q, basis2, "delta")
  expect_equal(a$h2, b$h2, ignore_attr = TRUE)
  expect_equal(a$rG, b$rG, ignore_attr = TRUE)
})

test_that("delta and exact methods agree when variances are small", {
  set.seed(3)
  tp <- comp_params(c(0.4, 0.3, 0.3), var_amount = 0.01)
  d <- to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  e <- to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, "exact", n_mc = 2e4)
  expect_equal(d$h2, e$h2, tolerance = 0.05, ignore_attr = TRUE)
})

test_that("a matrix of identical means gives the same answer as a vector", {
  tp <- comp_params(c(0.5, 0.3, 0.2))
  M <- matrix(tp$mu, 50, 2, byrow = TRUE)
  set.seed(1); a <- to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 1000)
  set.seed(1); b <- to_proportion_scale(M, tp$VA, tp$VR, tp$basis, n_mc = 1000)
  expect_equal(to_proportion_scale(M, tp$VA, tp$VR, tp$basis, "delta")$h2,
               to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, "delta")$h2)
  # same expectation; the two calls use the random stream differently
  expect_equal(a$h2, b$h2, tolerance = 0.2)
})

test_that("fixed-effect variance does not enter the phenotypic variance", {
  tp <- comp_params(c(0.5, 0.3, 0.2), var_amount = 0.05)
  # two groups whose means are far apart on the first coordinate
  M <- rbind(tp$mu + c(-1, 0), tp$mu + c(1, 0))[rep(1:2, 100), ]
  set.seed(2)
  both <- to_proportion_scale(M, tp$VA, tp$VR, tp$basis, n_mc = 4e4)
  lo <- to_proportion_scale(M[1, ], tp$VA, tp$VR, tp$basis, n_mc = 4e4)
  hi <- to_proportion_scale(M[2, ], tp$VA, tp$VR, tp$basis, n_mc = 4e4)
  # V_P is the average within-group variance, far below the total variance
  expect_equal(diag(both$VP), (diag(lo$VP) + diag(hi$VP)) / 2, tolerance = 0.05)
})

test_that("fixed_variance = 'include' adds the variance between means", {
  tp <- comp_params(c(0.5, 0.3, 0.2), var_amount = 0.05)
  M <- rbind(tp$mu + c(-1, 0), tp$mu + c(1, 0))[rep(1:2, 100), ]
  # ilr scale: the variance between the two means is exactly 1 on z1
  expect_equal(unname(compQG:::fixed_effect_cov(M, 2)), matrix(c(1, 0, 0, 0), 2))
  set.seed(3)
  ex <- to_proportion_scale(M, tp$VA, tp$VR, tp$basis, n_mc = 2e4)
  inc <- to_proportion_scale(M, tp$VA, tp$VR, tp$basis, n_mc = 2e4,
                             fixed_variance = "include")
  expect_true(all(diag(inc$VP) > diag(ex$VP)))
  expect_true(all(inc$h2 < ex$h2))
  # no covariates: the two conventions agree
  set.seed(4); a <- to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  b <- to_proportion_scale(tp$mu, tp$VA, tp$VR, tp$basis, "delta",
                           fixed_variance = "include")
  expect_equal(a$h2, b$h2)
  s_ex <- compQG:::comp_summaries(M, list(animal = tp$VA, units = tp$VR),
                                  tp$basis, "delta")
  s_in <- compQG:::comp_summaries(M, list(animal = tp$VA, units = tp$VR),
                                  tp$basis, "delta", fixed_variance = "include")
  expect_true(s_in["h2_logratio[p1/p2]"] < s_ex["h2_logratio[p1/p2]"])
})
