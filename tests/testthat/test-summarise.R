test_that("proportion-scale h2 and rG do not depend on the basis", {
  tp <- comp_params(c(0.5, 0.3, 0.15, 0.05), structure = "pleio")
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  basis2 <- comp_ilr_basis(4, rotation = Q)
  a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  b <- comp_to_proportion(drop(t(Q) %*% tp$mu), t(Q) %*% tp$VA %*% Q,
                           t(Q) %*% tp$VR %*% Q, basis2, "delta")
  expect_equal(a$h2, b$h2, ignore_attr = TRUE)
  expect_equal(a$rG, b$rG, ignore_attr = TRUE)
})

test_that("delta and exact methods agree when variances are small", {
  set.seed(3)
  tp <- comp_params(c(0.4, 0.3, 0.3), var_amount = 0.01)
  d <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  e <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "exact", n_mc = 2e4)
  expect_equal(d$h2, e$h2, tolerance = 0.05, ignore_attr = TRUE)
})

test_that("a matrix of identical means gives the same answer as a vector", {
  tp <- comp_params(c(0.5, 0.3, 0.2))
  M <- matrix(tp$mu, 50, 2, byrow = TRUE)
  set.seed(1); a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 1000)
  set.seed(1); b <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 1000)
  expect_equal(comp_to_proportion(M, tp$VA, tp$VR, tp$basis, "delta")$h2,
               comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")$h2)
  # same expectation; the two calls use the random stream differently
  expect_equal(a$h2, b$h2, tolerance = 0.2)
})

test_that("fixed-effect variance does not enter the phenotypic variance", {
  tp <- comp_params(c(0.5, 0.3, 0.2), var_amount = 0.05)
  # two groups whose means are far apart on the first coordinate
  M <- rbind(tp$mu + c(-1, 0), tp$mu + c(1, 0))[rep(1:2, 100), ]
  set.seed(2)
  both <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 4e4)
  lo <- comp_to_proportion(M[1, ], tp$VA, tp$VR, tp$basis, n_mc = 4e4)
  hi <- comp_to_proportion(M[2, ], tp$VA, tp$VR, tp$basis, n_mc = 4e4)
  # V_P is the average within-group variance, far below the total variance
  expect_equal(diag(both$VP), (diag(lo$VP) + diag(hi$VP)) / 2, tolerance = 0.05)
})

test_that("fixed_variance = 'include' adds the variance between means", {
  tp <- comp_params(c(0.5, 0.3, 0.2), var_amount = 0.05)
  M <- rbind(tp$mu + c(-1, 0), tp$mu + c(1, 0))[rep(1:2, 100), ]
  # ilr scale: the variance between the two means is exactly 1 on z1
  expect_equal(unname(compcore::fixed_effect_cov(M, 2)), matrix(c(1, 0, 0, 0), 2))
  set.seed(3)
  ex <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 2e4)
  inc <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 2e4,
                             fixed_variance = "include")
  expect_true(all(diag(inc$VP) > diag(ex$VP)))
  expect_true(all(inc$h2 < ex$h2))
  # no covariates: the two conventions agree
  set.seed(4); a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  b <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta",
                           fixed_variance = "include")
  expect_equal(a$h2, b$h2)
  s_ex <- compQG:::comp_summaries(M, list(animal = tp$VA, units = tp$VR),
                                  tp$basis, "delta")
  s_in <- compQG:::comp_summaries(M, list(animal = tp$VA, units = tp$VR),
                                  tp$basis, "delta", fixed_variance = "include")
  expect_true(s_in["h2_logratio[p1/p2]"] < s_ex["h2_logratio[p1/p2]"])
})

test_that("coordinate h2 is diag(VA) / diag(VP), labelled by contrast", {
  partition <- cbind(c(1, 1, -1, -1), c(1, -1, 0, 0), c(0, 0, 1, -1))
  rownames(partition) <- c("a", "b", "c", "d")
  B <- comp_sbp_basis(partition)
  VA <- diag(c(0.2, 0.1, 0.3)); VP <- VA + diag(0.5, 3)
  VA[1, 2] <- VA[2, 1] <- 0.05
  h <- coord_summaries(VA, VP, B)
  expect_equal(unname(h[1:3]), c(0.2 / 0.7, 0.1 / 0.6, 0.3 / 0.8))
  expect_equal(names(h)[1:3], c("h2_coord[a+b / c+d]", "h2_coord[a / b]",
                                "h2_coord[c / d]"))
  # pairwise genetic correlations between the coordinates
  expect_equal(names(h)[4], "rG_coord[a+b / c+d ~ a / b]")
  expect_equal(unname(h[4:6]), c(0.05 / sqrt(0.2 * 0.1), 0, 0))
})

test_that("the first pivot coordinate's h2 is the clr h2 of the first part", {
  tp <- comp_params(c(0.5, 0.3, 0.15, 0.05), structure = "pleio")
  parts <- rownames(tp$basis)
  C_A <- tp$basis %*% tp$VA %*% t(tp$basis)
  C_P <- tp$basis %*% (tp$VA + tp$VR) %*% t(tp$basis)
  clr_h2 <- C_A[1, 1] / C_P[1, 1]
  # pivot basis with the other parts in a different order
  B2 <- comp_ilr_basis(4, parts = parts[c(1, 4, 2, 3)])
  B2 <- B2[parts, ]
  h_a <- coord_summaries(tp$VA, tp$VA + tp$VR, tp$basis)
  h_b <- coord_summaries(t(B2) %*% C_A %*% B2, t(B2) %*% C_P %*% B2, B2)
  expect_equal(unname(h_a[1]), clr_h2)
  expect_equal(unname(h_b[1]), clr_h2)
  # later coordinates depend on the order
  expect_false(isTRUE(all.equal(unname(h_a[2]), unname(h_b[2]))))
})

test_that("named log-ratios: h2 and rG are basis-free and match the clr", {
  tp <- comp_params(c(0.5, 0.3, 0.15, 0.05), structure = "pleio")
  parts <- rownames(tp$basis)
  W <- compcore::parse_logratios(c("p1/p4", "p2 / p4", "p1+p2/p3"), parts)
  expect_equal(colnames(W), c("p1/p4", "p2/p4", "p1+p2/p3"))
  expect_equal(unname(W[, 3]), c(0.5, 0.5, -1, 0))
  VP <- tp$VA + tp$VR
  a <- compcore::logratio_summaries(tp$VA, VP, tp$basis, W)
  # by hand on the clr scale
  C_A <- tp$basis %*% tp$VA %*% t(tp$basis)
  G <- t(W) %*% C_A %*% W
  expect_equal(unname(a["rG_logratio[p1/p4 ~ p2/p4]"]),
               G[1, 2] / sqrt(G[1, 1] * G[2, 2]))
  # the same under another basis
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  B2 <- tp$basis %*% Q
  b <- compcore::logratio_summaries(t(Q) %*% tp$VA %*% Q, t(Q) %*% VP %*% Q,
                                   B2, W)
  expect_equal(a, b)
  # pairwise ones already reported are not repeated
  s <- compQG:::comp_summaries(tp$mu, list(animal = tp$VA, units = tp$VR),
                               tp$basis, "delta", logratios = W)
  expect_equal(sum(names(s) == "h2_logratio[p1/p4]"), 1)
  expect_true("h2_logratio[p1+p2/p3]" %in% names(s))
  expect_equal(unname(s["h2_logratio[p1+p2/p3]"]),
               unname(a["h2_logratio[p1+p2/p3]"]))

  expect_error(compcore::parse_logratios("p1-p2", parts), "numerator/denominator")
  expect_error(compcore::parse_logratios("p1/p9", parts), "Unknown part")
  expect_error(compcore::parse_logratios("p1+p2/p2", parts), "only once")
})

test_that("outside-trait summaries match their definitions", {
  tp <- comp_params(c(a = 0.5, b = 0.3, c = 0.15, d = 0.05), structure = "pleio")
  B <- tp$basis; k <- ncol(B)
  b <- drop(t(B) %*% c(1, -1, 0, 0))            # trait tracks log(a / b)
  g <- drop(tp$VA %*% b)
  VAx <- drop(t(b) %*% tp$VA %*% b) + 0.2
  VA <- rbind(cbind(tp$VA, g), c(g, VAx))
  VR <- rbind(cbind(tp$VR, 0), c(rep(0, k), 0.8))
  V <- list(animal = VA, units = VR)
  s <- compQG:::comp_summaries(c(tp$mu, 0), V, B, "delta", traits = "x")
  expect_equal(unname(s["h2_trait[x]"]), VAx / (VAx + 0.8))
  expect_equal(unname(s["R2_genetic[x]"]),
               drop(t(g) %*% solve(tp$VA, g)) / VAx)
  # all of x's composition-linked genetics is in log(a / b): rG with it is
  # sqrt(R2)
  expect_equal(unname(s["rG_logratio_trait[x ~ a/b]"]),
               sqrt(unname(s["R2_genetic[x]"])))
  # proportion-scale covariances with the trait sum to zero across parts
  bt <- comp_to_proportion(tp$mu, tp$VA, tp$VR, B, "delta")
  cov_y <- drop(bt$J %*% g)
  expect_equal(sum(cov_y), 0)
  expect_equal(unname(s["rG_prop_trait[x ~ a]"]),
               cov_y[1] / sqrt(bt$VA[1, 1] * VAx))
  # the compositional summaries are unchanged by adding the trait
  s0 <- compQG:::comp_summaries(tp$mu, list(animal = tp$VA, units = tp$VR),
                                B, "delta")
  expect_equal(s[names(s0)], s0)
  # basis-free: the same under a rotated basis
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  Qf <- diag(k + 1); Qf[1:k, 1:k] <- Q
  V2 <- lapply(V, function(M) t(Qf) %*% M %*% Qf)
  s2 <- compQG:::comp_summaries(c(drop(t(Q) %*% tp$mu), 0), V2, B %*% Q,
                                "delta", traits = "x")
  keep <- grepl("trait|R2_genetic", names(s))
  expect_equal(s2[names(s)[keep]], s[keep])
})

test_that("evolvability rows: log-ratio V_A and CV_A of proportions", {
  tp <- comp_params(c(p1 = 0.5, p2 = 0.3, p3 = 0.2))
  s <- compQG:::comp_summaries(tp$mu, list(animal = tp$VA, units = tp$VR),
                               tp$basis, "delta")
  va <- compcore::variation_matrix(tp$VA, tp$basis)
  expect_equal(unname(s["VA_logratio[p1/p3]"]), va[1, 3])
  bt <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  expect_equal(unname(s[paste0("CVA_prop[", c("p1", "p2", "p3"), "]")]),
               unname(100 * sqrt(diag(bt$VA)) / bt$mean))
})

test_that("compcore::comp_vc_summary() agrees with the summaries here", {
  tp <- comp_params(c(0.5, 0.3, 0.15, 0.05), structure = "pleio")
  s <- compQG:::comp_summaries(tp$mu, list(animal = tp$VA, units = tp$VR),
                               tp$basis, "delta")
  v <- compcore::comp_vc_summary(tp$VA, tp$VR, tp$basis)
  shared <- intersect(names(v), names(s))
  expect_true(all(c("h2_min", "h2_max", "gmax_share") %in% shared))
  expect_true(any(grepl("^h2_logratio", shared)))
  gm <- grepl("^gmax\\[", shared)
  expect_equal(v[shared[!gm]], s[shared[!gm]])
  expect_equal(abs(sum(v[shared[gm]] * s[shared[gm]])), 1)
})
