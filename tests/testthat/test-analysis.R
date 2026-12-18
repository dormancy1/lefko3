cyp_mpm <- function() {
  sf <- cyp_stageframe()
  rlefko2(data = cyp_hfv(sf), stageframe = sf, year = "all",
    stages = c("stage3", "stage2", "stage1"),
    size = c("size3added", "size2added"), supplement = cyp_supp2(sf),
    yearcol = "year2", indivcol = "individ")
}

test_that("lambda3() equals the dominant eigenvalue", {
  m <- cyp_mpm()
  l <- lambda3(m)$lambda
  ev <- sapply(m$A, function(a) max(Re(eigen(a)$values)))
  expect_equal(l, ev, tolerance = 1e-8)
})

test_that("stable stage distribution and reproductive values are eigenvectors", {
  m <- cyp_mpm()
  a <- m$A[[1]]
  lam <- lambda3(m)$lambda[1]
  w <- stablestage3(m)$ss_prop[1:nrow(a)]
  v <- repvalue3(m)$rep_value[1:nrow(a)]
  expect_equal(sum(w), 1, tolerance = 1e-8)
  expect_equal(as.vector(a %*% w), lam * w, tolerance = 1e-6)
  expect_equal(as.vector(t(a) %*% v), lam * v, tolerance = 1e-6)
})

test_that("sensitivities match a numerical derivative of lambda", {
  m <- cyp_mpm()
  a <- m$A[[1]]
  s <- sensitivity3(m)$ah_sensmats[[1]]
  dom <- function(x) max(Re(eigen(x)$values))
  i <- which(a > 0, arr.ind = TRUE)[1, ]
  h <- 1e-6
  a2 <- a; a2[i[1], i[2]] <- a2[i[1], i[2]] + h
  expect_equal(s[i[1], i[2]], (dom(a2) - dom(a)) / h, tolerance = 1e-3)
})

test_that("elasticities sum to one", {
  m <- cyp_mpm()
  e <- elasticity3(m)
  expect_equal(sum(e$ah_elasmats[[1]]), 1, tolerance = 1e-8)
})

test_that("deterministic projection of one matrix grows at rate lambda", {
  mm <- lmean(cyp_mpm())   # the element-wise mean matrix
  p <- projection3(mm, times = 200, integeronly = FALSE, standardize = FALSE)
  pop <- colSums(p$projection[[1]][[1]])
  expect_equal(pop[201] / pop[200], lambda3(mm)$lambda[1], tolerance = 1e-6)
})

test_that("projection with several matrices matches matrix multiplication", {
  m <- cyp_mpm()
  p <- projection3(m, times = 10, integeronly = FALSE, standardize = FALSE)
  n <- p$projection[[1]][[1]]
  # with stochastic = FALSE the annual matrices are used in order, cycling
  n_check <- n[, 1]
  for (t in 1:10) {
    n_check <- m$A[[(t - 1) %% length(m$A) + 1]] %*% n_check
  }
  expect_equal(as.vector(n_check), n[, 11], tolerance = 1e-8)
})
