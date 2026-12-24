# Labels that occur within other labels or within variable names (e.g. patches
# 1 and 10, or group 2 in variable group2) must be matched exactly.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Ahistorical MPMs from models with fixed categorical terms, in which the levels
# of patch, stage group, and individual covariate a can be renamed
labelled_mpm <- function(patches = c("A", "B", "C"), groups = 0:2,
  covs = c("u", "v", "w"), fec_zi = FALSE) {
  
  sf <- cyp_stageframe()
  sf$group <- c(rep(groups[1], 6), rep(groups[2], 2), rep(groups[3], 3))
  d <- quiet(cyp_hfv(sf))
  d$patchid <- patches[match(d$patchid, c("A", "B", "C"))]
  d$group2 <- sf$group[match(d$stage2, sf$stage)]
  d$group1 <- 0
  d$indcova2 <- covs[1 + d$rowid %% 3]
  d$indcova1 <- d$indcova2
  
  sv <- quiet(glm(alive3 ~ size2added + as.factor(group2) + as.factor(year2) +
      as.factor(patchid) + as.factor(indcova2), data = d, family = "binomial"))
  d3 <- subset(d, alive3 == 1 & obsstatus3 == 1)
  sz <- lm(size3added ~ size2added, data = d3)
  dr <- subset(d, repstatus2 == 1)
  if (fec_zi) {
    fc <- quiet(pscl::zeroinfl(feca2 ~ size2added + as.factor(patchid) +
        as.factor(indcova2) | as.factor(patchid) + as.factor(indcova2),
      data = dr, dist = "poisson"))
  } else {
    fc <- glm(feca2 ~ size2added + as.factor(patchid), data = dr,
      family = "poisson")
  }
  
  pm <- create_pm(name_terms = TRUE)
  pm$modelparams[pm$mainparams == "patch"] <- "patchid"
  pm$modelparams[pm$mainparams == "surv3"] <- "alive3"
  pm$modelparams[pm$mainparams == "size3"] <- "size3added"
  pm$modelparams[pm$mainparams == "size2"] <- "size2added"
  pm$modelparams[pm$mainparams == "size1"] <- "size1added"
  pm$modelparams[pm$mainparams == "fec2"] <- "feca2"
  
  m <- quiet(flefko2(year = "all", patch = "all", stageframe = sf, data = d,
    supplement = cyp_supp2(sf), surv_model = sv, obs_model = 1, size_model = sz,
    repst_model = 1, fec_model = fc, paramnames = pm, inda = covs[2],
    random.inda = TRUE, reduce = FALSE))
  list(mpm = m, stageframe = sf, surv = sv, size = sz, cov = covs[2])
}

# Transitions among size-classified adults must equal the predictions of the
# vital rate models for the patch, year, stage group, and covariate level
expect_predicted <- function(x, info) {
  sf <- x$stageframe
  to <- which(sf$obsstatus == 1)
  for (i in seq_along(x$mpm$A)) {
    nd <- data.frame(size2added = sf$size[to], group2 = sf$group[to],
      year2 = as.numeric(x$mpm$labels$year2[i]),
      patchid = x$mpm$labels$patch[i], indcova2 = x$cov)
    s <- predict(x$surv, newdata = nd, type = "response")
    mu <- predict(x$size, newdata = nd)
    sig <- summary(x$size)$sigma
    expected <- sapply(seq_along(to), function(j) s[j] *
        (pnorm(sf$sizebin_max[to], mu[j], sig) -
            pnorm(sf$sizebin_min[to], mu[j], sig)))
    expect_equal(as.matrix(x$mpm$U[[i]])[to, to], expected,
      ignore_attr = TRUE, tolerance = 1e-6, info = info)
  }
}

test_that("patches are matched exactly in models with fixed patch terms", {
  base <- labelled_mpm()
  expect_predicted(base, "A, B, C")
  
  for (p in list(c("1", "10", "101"), c("X", "XY", "XYZ"),
      c("2004", "2005", "2006"), c("2", "22", "222"))) {
    x <- labelled_mpm(patches = p)
    expect_predicted(x, toString(p))
    expect_equal(x$mpm$A, base$mpm$A, info = toString(p))
  }
})

test_that("stage groups are matched exactly in models with group terms", {
  expect_predicted(labelled_mpm(groups = 0:2), "0, 1, 2")
  
  # Group 1 in time t-1, since group1 is part of each term's name
  sf <- cyp_stageframe()
  sf$group <- c(rep(0, 6), rep(1, 2), rep(2, 3))
  d <- quiet(cyp_hfv(sf))
  d$group2 <- sf$group[match(d$stage2, sf$stage)]
  d$group1 <- sf$group[pmax(match(d$stage1, sf$stage), 1, na.rm = TRUE)]
  sv <- quiet(glm(alive3 ~ size2added + as.factor(group1), data = d,
    family = "binomial"))
  sz <- lm(size3added ~ size2added, data = subset(d, alive3 == 1 &
      obsstatus3 == 1))
  pm <- create_pm(name_terms = TRUE)
  pm$modelparams[pm$mainparams == "surv3"] <- "alive3"
  pm$modelparams[pm$mainparams == "size3"] <- "size3added"
  pm$modelparams[pm$mainparams == "size2"] <- "size2added"
  pm$modelparams[pm$mainparams == "size1"] <- "size1added"
  m <- quiet(flefko3(year = 2005, stageframe = sf, data = d,
    supplement = cyp_supp3(sf), surv_model = sv, obs_model = 1, size_model = sz,
    repst_model = 1, fec_model = 1, paramnames = pm, reduce = FALSE))
  
  hs <- m$hstages
  to <- which(sf$obsstatus == 1)
  u <- as.matrix(m$U[[1]])
  got <- expected <- NULL
  for (s1 in to) for (s2 in to) {
    nd <- data.frame(size2added = sf$size[s2], group1 = sf$group[s1])
    mu <- predict(sz, newdata = nd)
    sig <- summary(sz)$sigma
    expected <- c(expected, predict(sv, newdata = nd, type = "response") *
        (pnorm(sf$sizebin_max[to], mu, sig) - pnorm(sf$sizebin_min[to], mu, sig)))
    col <- which(hs$stage_2 == sf$stage[s2] & hs$stage_1 == sf$stage[s1])
    rows <- match(paste(sf$stage[to], sf$stage[s2]), paste(hs$stage_2, hs$stage_1))
    got <- c(got, u[rows, col])
  }
  expect_equal(got, expected, tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("levels of categorical covariates are matched exactly", {
  for (v in list(c("1", "10", "101"), c("a", "ab", "abc"), c("1", "2", "3"),
      c("10", "1", "101"))) {
    expect_predicted(labelled_mpm(covs = v), toString(v))
  }
})

test_that("levels are matched exactly in zero-inflated fecundity models", {
  skip_if_not_installed("pscl")
  base <- labelled_mpm(fec_zi = TRUE)$mpm
  expect_equal(labelled_mpm(patches = c("1", "10", "101"), fec_zi = TRUE)$mpm$F,
    base$F)
  expect_equal(labelled_mpm(covs = c("1", "10", "101"), fec_zi = TRUE)$mpm$F,
    base$F)
})

patch_projection <- function(patches, reps = 2, times = 3) {
  sf <- cyp_stageframe()
  d <- quiet(cyp_hfv(sf))
  d$patchid <- patches[match(d$patchid, c("A", "B", "C"))]
  d <- d[!is.na(d$patchid), ]
  m <- quiet(rlefko2(data = d, stageframe = sf, year = "all", patch = "all",
    stages = c("stage3", "stage2"), supplement = cyp_supp2(sf),
    yearcol = "year2", patchcol = "patchid", indivcol = "individ"))
  quiet(projection3(m, times = times, nreps = reps, stochastic = TRUE))
}

# Every projection in the inputs must occur in the output under its own patch
check_append <- function(a, b, out) {
  pa <- a$labels$patch
  pb <- b$labels$patch
  expect_equal(out$labels$patch, c(pa, setdiff(pb, pa)))
  for (i in seq_along(out$labels$patch)) {
    p <- out$labels$patch[i]
    ia <- which(pa == p)
    ib <- which(pb == p)
    from_a <- if (length(ia) > 0) a$projection[[ia]]
    from_b <- if (length(ib) > 0) b$projection[[ib]]
    expect_equal(out$projection[[i]], c(from_a, from_b), info = p)
    size_a <- if (length(ia) > 0) a$pop_size[[ia]]
    size_b <- if (length(ib) > 0) b$pop_size[[ib]]
    expect_equal(as.matrix(out$pop_size[[i]]), rbind(size_a, size_b),
      ignore_attr = TRUE, info = p)
  }
  expect_equal(sort(unique(out$control[, 1])), seq_along(out$labels$patch))
}

test_that("append_lP() combines projections of the same patch only", {
  for (p in list(c("A", "B", "C"), c("1", "10", "101"), c("X", "XY", "XYZ"))) {
    a <- patch_projection(p)
    b <- patch_projection(p, reps = 3)
    check_append(a, b, append_lP(a, b))
  }
})

test_that("append_lP() adds patches that occur in only one projection", {
  a <- patch_projection(c("1", "2", NA))
  b <- patch_projection(c("1", "10", "2"), reps = 3)
  check_append(a, b, append_lP(a, b))
  check_append(b, a, append_lP(b, a))
  
  b <- patch_projection(c("3", "10", NA))
  check_append(a, b, append_lP(a, b))
})

test_that("append_lP() can be used repeatedly", {
  a <- patch_projection(c("1", "10", "101"))
  two <- append_lP(a, a)
  three <- append_lP(two, a)
  check_append(two, a, three)
  # Three projections of each patch, and of the mean across patches
  expect_equal(nrow(three$control), 12)
  expect_equal(nrow(append_lP(a, two)$control), 12)
})
