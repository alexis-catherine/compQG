test_that("simulate_pedigree() has the expected shape and order", {
  set.seed(1)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 5)
  expect_equal(nrow(ped), 180)
  expect_true(all(is.na(ped$dam[ped$gen == 0])))
  # every parent appears before its offspring
  expect_true(all(match(ped$sire, ped$animal) < seq_len(nrow(ped)), na.rm = TRUE))
  expect_true(all(match(ped$dam, ped$animal) < seq_len(nrow(ped)), na.rm = TRUE))
})

test_that("comp_params() returns valid covariance matrices", {
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.15, d = 0.05), structure = "pleio")
  expect_s3_class(tp, "comp_params")
  expect_equal(dim(tp$VA), c(3, 3))
  expect_true(all(eigen(tp$VA)$values > 0))
  expect_true(all(eigen(tp$VR)$values > 0))
  expect_equal(drop(comp_ilr_inv(tp$mu, tp$basis)), tp$centre, ignore_attr = TRUE)
})

test_that("simulated compositions are valid", {
  set.seed(2)
  ped <- simulate_pedigree(n_gen = 2, n_per_gen = 60, n_sires = 5)
  dat <- simulate_comp(ped, comp_params())
  Y <- as.matrix(dat[-1])
  expect_equal(nrow(dat), nrow(ped))
  expect_equal(unname(rowSums(Y)), rep(1, nrow(Y)))
  expect_true(all(Y > 0))

  # count sampling with a rare part: zeros are replaced, rows still closed
  datc <- simulate_comp(ped, comp_params(c(0.6, 0.39, 0.01)), counts = 50)
  Yc <- as.matrix(datc[-1])
  expect_equal(unname(rowSums(Yc)), rep(1, nrow(Yc)))
  expect_true(all(Yc > 0))
})
