# check_fits() on a lefkoModList returns one data frame with a bootstrap column

make_suite <- function(seed) {
  set.seed(seed)
  d <- data.frame(g = rep(1:8, each = 10))
  d$z <- stats::rbinom(80, 1, stats::plogis(rep(stats::rnorm(8), each = 10)))
  m <- suppressWarnings(lme4::glmer(z ~ (1 | g), data = d,
    family = "binomial"))
  ms <- list(survival_model = m, survival_table = 1, fecundity_model = 1,
    fecundity_table = 1)
  class(ms) <- "lefkoMod"
  ms
}

test_that("check_fits() stacks bootstrapped suites with a bootstrap column", {
  one <- make_suite(1)
  boots <- list(make_suite(1), make_suite(2), make_suite(3))
  class(boots) <- "lefkoModList"
  
  single <- check_fits(one)
  expect_named(single, c("vitalrate", "candidates", "failed", "degenerate"))
  
  out <- check_fits(boots)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("bootstrap", "vitalrate", "candidates", "failed",
    "degenerate"))
  expect_equal(out$bootstrap, 1:3)
  expect_equal(out[out$bootstrap == 1, -1], single, ignore_attr = TRUE)
  expect_equal(rownames(out), as.character(1:3))
})

test_that("check_fits() rejects bad lefkoModList input", {
  boots <- list(make_suite(1), list(a = 1))
  class(boots) <- "lefkoModList"
  expect_error(check_fits(boots), "Element\\(s\\) 2")
  
  empty <- list()
  class(empty) <- "lefkoModList"
  expect_error(check_fits(empty), "empty")
  
  expect_error(check_fits(list(1)), "lefkoMod or lefkoModList")
})
