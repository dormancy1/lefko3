# Coefficients and residual standard deviations must be used correctly when
# building function-based MPMs

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Models with stage group effects, for any set of three group numbers
group_models <- function(groups, size_fit = lm) {
  sf <- cyp_stageframe()
  sf$group <- c(rep(groups[1], 6), rep(groups[2], 2), rep(groups[3], 3))
  d <- quiet(cyp_hfv(sf))
  d$group2 <- sf$group[match(d$stage2, sf$stage)]
  d$group1 <- groups[1]
  
  sv <- quiet(glm(alive3 ~ size2added + as.factor(group2) + as.factor(year2),
    data = d, family = "binomial"))
  sz <- size_fit(size3added ~ size2added + as.factor(group2) + as.factor(year2),
    data = subset(d, alive3 == 1 & obsstatus3 == 1))
  fc <- glm(feca2 ~ size2added, data = subset(d, repstatus2 == 1),
    family = "poisson")
  
  pm <- create_pm(name_terms = TRUE)
  pm$modelparams[pm$mainparams == "surv3"] <- "alive3"
  pm$modelparams[pm$mainparams == "size3"] <- "size3added"
  pm$modelparams[pm$mainparams == "size2"] <- "size2added"
  pm$modelparams[pm$mainparams == "size1"] <- "size1added"
  pm$modelparams[pm$mainparams == "fec2"] <- "feca2"
  list(stageframe = sf, data = d, surv = sv, size = sz, fec = fc, pm = pm)
}

group_mpm <- function(x) {
  quiet(flefko2(year = "all", stageframe = x$stageframe, data = x$data,
    supplement = cyp_supp2(x$stageframe), surv_model = x$surv, obs_model = 1,
    size_model = x$size, repst_model = 1, fec_model = x$fec, paramnames = x$pm,
    reduce = FALSE))
}

# Uses the residual standard deviation given by sigma()
expect_group_predictions <- function(x, info) {
  m <- group_mpm(x)
  sf <- x$stageframe
  to <- which(sf$obsstatus == 1)
  for (i in seq_along(m$U)) {
    nd <- data.frame(size2added = sf$size[to], group2 = sf$group[to],
      year2 = as.numeric(m$labels$year2[i]))
    s <- predict(x$surv, newdata = nd, type = "response")
    mu <- predict(x$size, newdata = nd)
    expected <- sapply(seq_along(to), function(j) s[j] *
        (pnorm(sf$sizebin_max[to], mu[j], sigma(x$size)) -
            pnorm(sf$sizebin_min[to], mu[j], sigma(x$size))))
    expect_equal(as.matrix(m$U[[i]])[to, to], expected, ignore_attr = TRUE,
      tolerance = 1e-6, info = info)
  }
}

test_that("stage groups can have any numbers", {
  for (g in list(0:2, 1:3, 2:4, c(0, 5, 9), c(1, 2, 12))) {
    expect_group_predictions(group_models(g), toString(g))
  }
})

test_that("sigma accounts for all coefficients in lm and gaussian glm models", {
  expect_group_predictions(group_models(0:2, lm), "lm")
  expect_group_predictions(group_models(0:2, glm), "glm")
})

test_that("f_projection3() gives the same results for any group numbers", {
  project <- function(g) {
    x <- group_models(g)
    sv <- start_input(group_mpm(x), stage2 = c("Sm", "Lg"), value = 100)
    p <- quiet(f_projection3(format = 3, data = x$data, times = 4,
      stageframe = x$stageframe, supplement = cyp_supp2(x$stageframe),
      surv_model = x$surv, obs_model = 1, size_model = x$size, repst_model = 1,
      fec_model = x$fec, paramnames = x$pm, start_frame = sv,
      integeronly = FALSE))
    p$projection[[1]][[1]]
  }
  base <- project(0:2)
  expect_true(all(is.finite(base)))
  for (g in list(1:3, c(1, 2, 12))) expect_equal(project(g), base,
    info = toString(g))
})

# Imported vital rate models without any data
cyp_vrm <- function() {
  sf <- cyp_stageframe()
  sf$group <- c(rep(0, 6), rep(1, 2), rep(2, 3))
  v <- vrm_import(years = 2004:2005, groups = 0:2, zi = TRUE,
    dist.fec = "poisson", use.juv = TRUE)
  v$vrm_frame$surv[1:2] <- c(0.5, 0.1)
  v$vrm_frame$sizea[1:2] <- c(2, 0.6)
  v$vrm_frame$fec[1:2] <- c(0.3, 0.05)
  for (i in c("obs", "sizeb", "sizec", "repst", "jsurv", "jobs", "jsizea",
      "jsizeb", "jsizec", "jrepst", "jmatst")) v$vrm_frame[[i]][1] <- 1
  v$st_frame[3] <- 2
  list(stageframe = sf, vrm = v)
}

vrm_mpm <- function(sf, v) {
  quiet(flefko2(stageframe = sf, modelsuite = v, supplement = cyp_supp2(sf),
    reduce = FALSE))
}

test_that("group effects in imported vital rate models are used", {
  x <- cyp_vrm()
  size <- x$stageframe$size[7:11]
  eff <- c(0, 0.7, -0.4)
  base <- vrm_mpm(x$stageframe, x$vrm)
  
  v <- x$vrm
  v$group2_frame$surv <- eff
  v$group2_frame$fec <- eff
  m <- vrm_mpm(x$stageframe, v)
  g <- eff[x$stageframe$group[7:11] + 1]
  
  eta <- 0.5 + 0.1 * size
  surv_ratio <- plogis(eta + g) / plogis(eta)
  expect_equal(colSums(m$U[[1]])[7:11] / colSums(base$U[[1]])[7:11], surv_ratio,
    ignore_attr = TRUE)
  expect_equal(m$F[[1]][1, 7:11] / base$F[[1]][1, 7:11], exp(g),
    ignore_attr = TRUE)
})

test_that("group effects in time t-1 in imported vital rate models are used", {
  x <- cyp_vrm()
  eff <- c(0, 0.7, -0.4)
  h_mpm <- function(v) quiet(flefko3(stageframe = x$stageframe, modelsuite = v,
    supplement = cyp_supp3(x$stageframe), reduce = FALSE))
  base <- h_mpm(x$vrm)
  v <- x$vrm
  v$group1_frame$surv <- eff
  m <- h_mpm(v)
  
  sizes <- c("XSm", "Sm", "Md", "Lg", "XLg")
  hs <- base$hstages
  cols <- which(hs$stage_2 %in% sizes[3:5] & hs$stage_1 %in% sizes)
  sf <- x$stageframe
  eta <- 0.5 + 0.1 * sf$size[match(hs$stage_2[cols], sf$stage)]
  g <- eff[sf$group[match(hs$stage_1[cols], sf$stage)] + 1]
  expect_equal(colSums(m$U[[1]])[cols] / colSums(base$U[[1]])[cols],
    plogis(eta + g) / plogis(eta), ignore_attr = TRUE)
})

test_that("zero-inflation is used if any binomial term is not zero", {
  x <- cyp_vrm()
  size <- x$stageframe$size[7:11]
  base <- vrm_mpm(x$stageframe, x$vrm)$F[[1]][1, 7:11]
  zi_ratio <- function(v) vrm_mpm(x$stageframe, v)$F[[1]][1, 7:11] / base
  
  # Without any binomial terms, fecundity is not zero-inflated
  expect_equal(base, 0.5 * exp(0.3 + 0.05 * size), ignore_attr = TRUE)
  
  # Fixed terms only
  v <- x$vrm
  v$vrm_frame$fec_zi[1:2] <- c(1, -0.2)
  expect_equal(zi_ratio(v), 1 - plogis(1 - 0.2 * size), ignore_attr = TRUE)
  
  # Group terms only
  v <- x$vrm
  v$group2_frame$fec_zi <- c(0, 0.8, -0.8)
  expect_equal(zi_ratio(v), 1 - plogis(c(0.8, 0.8, -0.8, -0.8, -0.8)),
    ignore_attr = TRUE)
  
  # Year terms that sum to zero
  v <- x$vrm
  v$year_frame$fec_zi <- c(0.5, -0.5)
  expect_equal(zi_ratio(v), rep(1 - plogis(0.5), 5), ignore_attr = TRUE)
})

test_that("coefficients that could not be estimated are treated as 0", {
  x <- group_models(0:2)
  x$pm$modelparams[x$pm$mainparams == "repst2"] <- "repstatus2"
  y <- x
  
  # All fecundity data is from reproductive plants, and size1added is set to twice
  # size2added, so neither term can be estimated
  y$fec <- glm(feca2 ~ size2added + repstatus2, family = "poisson",
    data = subset(x$data, repstatus2 == 1))
  y$data$size1added <- 2 * y$data$size2added
  y$size <- lm(size3added ~ size2added + as.factor(group2) + as.factor(year2) +
      size1added, data = subset(y$data, alive3 == 1 & obsstatus3 == 1))
  expect_true(anyNA(coef(y$fec)))
  expect_true(anyNA(coef(y$size)))
  
  m1 <- group_mpm(x)
  m2 <- group_mpm(y)
  for (i in c("A", "U", "F")) {
    expect_true(all(is.finite(as.matrix(m2[[i]][[1]]))))
    expect_equal(lapply(m2[[i]], as.matrix), lapply(m1[[i]], as.matrix))
  }
  expect_gt(sum(m1$F[[1]]), 0)
})
