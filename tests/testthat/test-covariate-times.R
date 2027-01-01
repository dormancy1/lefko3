# Covariate values for the year before the first occasion, and covariates in
# projections longer than the dataset

sf <- cyp_stageframe()
quiet <- function(x) suppressWarnings(suppressMessages(x))

cov_models <- function() {
  years <- 2004:2008
  v <- vrm_import(years = years, patches = c("A", "B", "C"),
    interactions = FALSE, zi = FALSE, dist.sizea = "gaussian",
    dist.fec = "gaussian")
  v$vrm_frame$surv[1] <- 1.1
  v$vrm_frame$obs[1] <- 1.3
  v$vrm_frame$sizea[1] <- 2.2
  v$vrm_frame$repst[1] <- 1
  v$vrm_frame$fec[1] <- 1
  v$sigma_theta$sigma[1] <- 1.2
  for (i in c("indcova2", "indcovb1", "annucova1", "annucovc2")) {
    v$vrm_frame$surv[v$vrm_frame$main_effect_1 == i] <- 0.3
  }
  for (i in c("indcova1", "indcovc1", "annucovb1", "annucovc1")) {
    v$vrm_frame$sizea[v$vrm_frame$main_effect_1 == i] <- 0.5
  }
  v$year_frame$surv <- c(-0.2, 0.1, 0.3, -0.1, 0)
  v
}

covs <- c("inda", "indb", "indc", "annua", "annub", "annuc")
x <- c(0.2, 0.9, 1.6, 0.4, 1.1)

test_that("an extra first value is used for time t-1 of the first occasion", {
  v <- cov_models()
  f <- function(...) quiet(flefko3(stageframe = sf, modelsuite = v,
    supplement = cyp_supp3(sf), reduce = FALSE, patch = "A", ...))
  for (i in covs) {
    f_i <- function(y, ...) do.call(f, c(setNames(list(y), i), list(...)))
    plain <- f_i(x)
    zero <- f_i(c(0, x))
    extra <- f_i(c(3, x))
    expect_equal(zero$A, plain$A, info = i)
    expect_equal(extra$A[2:5], plain$A[2:5], info = i)
    
    # Two values give times t-1 and t when other than two occasions are used
    pair <- f_i(c(3, x[1]), year = "2004")
    expect_equal(extra$A[[1]], pair$A[[1]], info = i)
  
    # Chosen years use the same values
    part <- f_i(c(3, x), year = c("2004", "2007"))
    expect_equal(part$A, extra$A[c(1, 4)], info = i)
    expect_error(f_i(c(3, 3, x)), info = i)
  }
  expect_false(isTRUE(all.equal(f(inda = c(3, x))$A[[1]], f(inda = x)$A[[1]])))
})

test_that("projections use the covariate values of each projected time", {
  v <- cov_models()
  z <- c(0.2, 0.9, 1.6, 0.4, 1.1, 2.3, 0.1, 1.9)
  n <- length(z)
  one <- function(now, before, yr) {
    quiet(flefko3(stageframe = sf, modelsuite = v, supplement = cyp_supp3(sf),
      reduce = FALSE, patch = "A", year = yr, inda = c(before, now),
      annub = c(before, now), annuc = c(before, now)))$A[[1]]
  }
  proj <- function(terms) {
    quiet(f_projection3(format = 1, stageframe = sf, modelsuite = v,
      supplement = cyp_supp3(sf), data = cyp_hfv(sf), patch = "A", times = n,
      ind_terms = data.frame(terms, 0, 0), 
      ann_terms = data.frame(0, terms, terms), growthonly = TRUE,
      quiet = TRUE))$projection[[1]][[1]]
  }
  sizes <- function(before) {
    yrs <- rep(as.character(2004:2008), length.out = n)
    N <- matrix(1, nrow = 121, ncol = n + 1)
    for (i in 1:n) {
      b <- if (i == 1) before else z[i - 1]
      N[, i + 1] <- as.vector(one(z[i], b, yrs[i]) %*% N[, i])
    }
    N
  }
  p0 <- proj(z)
  expect_gt(min(colSums(p0)), 1)
  expect_equal(unname(p0), sizes(0))
  expect_equal(unname(proj(c(3, z))), sizes(3))
})
