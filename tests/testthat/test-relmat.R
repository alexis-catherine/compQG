test_that("relmat takes a relationship matrix or a phylogeny", {
  skip_on_cran()
  skip_if_not_installed("ape")
  set.seed(5)
  tree <- ape::rcoal(60)
  A <- ape::vcv(tree, corr = TRUE)
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.2))
  z <- t(chol(A)) %*% matrix(rnorm(60 * 2), 60) %*% chol(tp$VA) +
    matrix(rnorm(60 * 2), 60) %*% chol(tp$VR)
  y <- comp_ilr_inv(sweep(z, 2, tp$mu, "+"), tp$basis)
  dat <- data.frame(animal = tree$tip.label, y)
  names(dat)[-1] <- c("a", "b", "c")

  fit_p <- fit_comp_animal(dat, c("a", "b", "c"), relmat = tree,
                           nitt = 600, burnin = 100, thin = 5)
  expect_equal(fit_p$relationship, "phylogeny")
  fit_m <- fit_comp_animal(dat, c("a", "b", "c"), relmat = A,
                           nitt = 600, burnin = 100, thin = 5)
  expect_equal(fit_m$relationship, "matrix")
  expect_true("h2_logratio[a/b]" %in%
                compQG(fit_m, prop_method = "delta")$parameter)

  expect_error(fit_comp_animal(dat, c("a", "b", "c")), "either")
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), relmat = A,
                               maternal = TRUE), "need a pedigree")
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), relmat = A - diag(2, 60)),
               "positive definite")
  B <- A; dimnames(B) <- NULL
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), relmat = B),
               "row and column names")
  tree2 <- tree; tree2$edge.length <- NULL
  expect_error(fit_comp_animal(dat, c("a", "b", "c"), relmat = tree2),
               "branch lengths")
})
