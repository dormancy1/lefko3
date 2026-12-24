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

# Sm occurs within XSm, and Lg within XLg, in the Cypripedium stageframe
start_vectors <- function(mpm, ...) {
  sv <- start_input(mpm, ...)
  p <- projection3(mpm, times = 1, start_frame = sv, integeronly = FALSE,
    standardize = FALSE)
  expected <- rep(0, nrow(mpm$A[[1]]))
  expected[sv$row_num] <- sv$value
  list(used = p$projection[[1]][[1]][, 1], expected = expected)
}

test_that("projection3 matches start_frame stages by exact name", {
  v <- start_vectors(cyp_mpm(), stage2 = c("XSm", "Sm", "Lg", "XLg"),
    value = c(1, 20, 300, 4000))
  expect_equal(v$used, v$expected)
  
  # the result does not depend on the order of the start frame
  v2 <- start_vectors(cyp_mpm(), stage2 = c("Lg", "XLg", "Sm", "XSm"),
    value = c(300, 4000, 20, 1))
  expect_equal(v2$used, v$used)
})

test_that("projection3 matches start_frame stage pairs by exact name", {
  sf <- cyp_stageframe()
  m <- rlefko3(data = cyp_hfv(sf), stageframe = sf, year = "all",
    stages = c("stage3", "stage2", "stage1"), supplement = cyp_supp3(sf),
    yearcol = "year2", indivcol = "individ")
  v <- start_vectors(m, stage2 = c("Lg", "XLg", "Lg", "Sm"),
    stage1 = c("Lg", "Lg", "XLg", "XSm"), value = c(1, 20, 300, 4000))
  expect_equal(v$used, v$expected)
})

test_that("projection3 stops if a start_frame stage is not in the MPM", {
  m <- cyp_mpm()
  sv <- start_input(m, stage2 = c("Sm", "Lg"), value = 10)
  sv$stage2[2] <- "Huge"
  expect_error(projection3(m, times = 2, start_frame = sv), "Huge")
})

