# drop_data() removes stored data without changing the models or the matrices
# built from them.

test_that("drop_data() removes subdata and keeps GLM-based matrices", {
  sf <- cyp_stageframe()
  d <- cyp_hfv(sf)
  ms <- suppressWarnings(modelsearch(d, historical = FALSE, approach = "glm",
    vitalrates = c("surv", "size", "fec"), sizedist = "gaussian",
    fecdist = "poisson", suite = "size", size = c("size3added", "size2added",
      "size1added"), quiet = TRUE))
  expect_false(is.null(ms$subdata))
  
  sm <- drop_data(ms)
  expect_s3_class(sm, "lefkoMod")
  expect_null(sm$subdata)
  expect_setequal(names(sm), setdiff(names(ms), "subdata"))
  expect_lt(length(serialize(sm, NULL)), length(serialize(ms, NULL)))
  
  for (v in c("survival_model", "size_model", "fecundity_model")) {
    expect_equal(stats::coef(sm[[v]]), stats::coef(ms[[v]]))
  }
  
  m1 <- flefko2(stageframe = sf, modelsuite = ms, data = d,
    supplement = cyp_supp2(sf))
  m2 <- flefko2(stageframe = sf, modelsuite = sm, data = d,
    supplement = cyp_supp2(sf))
  expect_equal(m2$A, m1$A)
  
  expect_error(refit_vrm(sm, "survival"), "data subsets")
  expect_error(drop_data(d), "lefkoMod")
  expect_error(drop_data(ms, envs = NA), "TRUE or FALSE")
})

test_that("drop_data() shrinks mixed models and keeps their matrices", {
  skip_on_cran()
  sf <- cyp_stageframe()
  d <- cyp_hfv(sf)
  ms <- suppressWarnings(modelsearch(d, historical = FALSE, approach = "mixed",
    vitalrates = c("surv", "size", "fec"), sizedist = "gaussian",
    fecdist = "poisson", suite = "size", size = c("size3added", "size2added",
      "size1added"), indiv = "individ", year = "year2", quiet = TRUE))
  
  sm <- drop_data(ms)
  expect_null(sm$subdata)
  
  # Most of the stored data sit in the models' formula environments
  only_sub <- drop_data(ms, envs = FALSE)
  expect_lt(length(serialize(sm, NULL)),
    0.75 * length(serialize(only_sub, NULL)))
  
  expect_equal(lme4::fixef(sm$survival_model), lme4::fixef(ms$survival_model))
  expect_equal(as.numeric(stats::logLik(sm$size_model)),
    as.numeric(stats::logLik(ms$size_model)))
  
  m1 <- flefko2(stageframe = sf, modelsuite = ms, data = d,
    supplement = cyp_supp2(sf))
  m2 <- flefko2(stageframe = sf, modelsuite = sm, data = d,
    supplement = cyp_supp2(sf))
  expect_equal(m2$A, m1$A)
  
  expect_s3_class(check_fits(sm), "data.frame")
  expect_no_error(utils::capture.output(summary(sm)))
})
