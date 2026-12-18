# fleslie() must use the expected value of a zero-inflated fecundity model,
# (1 - P(structural zero)) * conditional mean, as flefko2() does.

test_that("fleslie() fecundity matches zero-inflated model predictions", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  data(cypdata)
  d <- verticalize3(data = cypdata, noyears = 6, firstyear = 2004,
    patchidcol = "patch", individcol = "plantid", blocksize = 4,
    sizeacol = "Inf2.04", sizebcol = "Inf.04", sizeccol = "Veg.04",
    repstracol = "Inf.04", repstrbcol = "Inf2.04", fecacol = "Pod.04",
    stagesize = "sizeadded", NAas0 = TRUE, age_offset = 2)
  ms <- suppressWarnings(modelsearch(d, historical = FALSE, approach = "mixed",
    suite = "cons", bestfit = "AICc&k", age = "obsage",
    vitalrates = c("surv", "fec"), fecdist = "poisson", indiv = "individ",
    year = "year2", year.as.random = TRUE, show.model.tables = TRUE,
    fec.zero = TRUE, zi.random = FALSE, global.only = TRUE, test.age = TRUE,
    quiet = TRUE))
  fm <- ms$fecundity_model
  expect_s3_class(fm, "glmmTMB")
  
  fmod <- 640
  mp <- fleslie(data = d, modelsuite = ms, last_age = 7, fecage_min = 3,
    fecmod = fmod)
  
  yrs <- sort(unique(as.character(ms$subdata$fec.data$year2)))
  nd <- data.frame(obsage = 3:7, year2 = yrs[1], individ = "new_indiv")
  expected <- stats::predict(fm, newdata = nd, type = "response",
    allow.new.levels = TRUE) * fmod
  
  # The first matrix corresponds to the first year
  got <- as.numeric(mp$A[[1]][1, 3:7])
  expect_equal(got, as.numeric(expected), tolerance = 1e-5)
})
