# modelsearch(), check_fits() and refit_vrm(). Model fitting is slow, so these
# tests do not run on CRAN.

test_that("modelsearch() output is consistent and refit_vrm() works", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- cyp_hfv()
  ms <- suppressWarnings(modelsearch(d, historical = FALSE, approach = "mixed",
    vitalrates = c("surv", "obs", "size", "repst", "fec"), suite = "size",
    size = c("size3added", "size2added", "size1added"), sizedist = "negbin",
    size.trunc = TRUE, fecdist = "poisson", fec.zero = TRUE, quiet = TRUE))
  expect_s3_class(ms, "lefkoMod")
  # every vital rate's data subset is named <rate>.data
  expect_true(all(c("surv.data", "obs.data", "size.data", "repst.data",
    "fec.data") %in% names(ms$subdata)))
  # repstatus2 is constant in the fecundity subset, so it is dropped
  expect_false(any(grepl("repstatus2", deparse(formula(ms$fecundity_model)))))
  fits <- check_fits(ms)
  expect_s3_class(fits, "data.frame")
  expect_true(all(c("vitalrate", "candidates", "failed", "degenerate") %in%
    names(fits)))
  # an unchanged refit reproduces modelsearch()'s choice
  r <- refit_vrm(ms, "survival", drop_constant = FALSE)
  expect_equal(deparse(formula(r$survival_model)),
    deparse(formula(ms$survival_model)))
  r2 <- refit_vrm(ms, "survival", drop = "(1 | individ)")
  expect_false(any(grepl("individ", deparse(formula(r2$survival_model)))))
})

test_that("zi.random = FALSE keeps random terms out of the zero-inflation part", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- cyp_hfv()
  ms <- suppressWarnings(modelsearch(d, historical = FALSE, approach = "mixed",
    vitalrates = c("surv", "repst", "fec"), suite = "size",
    size = c("size3added", "size2added", "size1added"), fecdist = "poisson",
    fec.zero = TRUE, zi.random = FALSE, quiet = TRUE))
  zi <- ms$fecundity_model$modelInfo$allForm$ziformula
  expect_false(any(grepl("|", deparse(zi), fixed = TRUE)))
  expect_equal(check_fits(ms)$failed[check_fits(ms)$vitalrate == "fecundity"], 0)
})

test_that("check_fits() and refit_vrm() reject invalid input", {
  expect_error(check_fits(1), "lefkoMod")
  expect_error(refit_vrm(1, "survival"), "lefkoMod")
})
