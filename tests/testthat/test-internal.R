# Internal helpers used by modelsearch()

test_that(".drop_invariant_terms() removes constant terms and interactions", {
  f <- lefko3:::.drop_invariant_terms
  d <- data.frame(y = 0:3, a = 1:4, r = 1, yr = c(1, 1, 2, 2), p = "A")
  expect_equal(f("y ~ a + r + a:r + (1 | yr)", d)$formula, "y ~ a + (1 | yr)")
  expect_equal(f("y ~ a * r", d)$formula, "y ~ a")
  expect_equal(f("y ~ r", d)$formula, "y ~ 1")
  expect_equal(f("y ~ a + as.factor(p)", d)$dropped, "as.factor(p)")
  # random terms are left alone, even if their grouping variable is constant
  expect_equal(f("y ~ a + (1 | p)", d)$formula, "y ~ a + (1 | p)")
  expect_equal(f("none", d)$formula, "none")
})

test_that(".fixed_part_formula() keeps only fixed terms", {
  f <- lefko3:::.fixed_part_formula
  expect_equal(deparse(f("y ~ a + b + (1 | yr) + (1 | individ)")), "~a + b")
  expect_equal(deparse(f("y ~ (1 | yr)")), "~1")
})

test_that("random-effect checks ignore identity-link models", {
  # In Gaussian models, random-effect SDs are on the response scale, so a
  # large SD is not a sign of a degenerate fit
  set.seed(1)
  d <- data.frame(g = rep(1:10, each = 10), id = rep(1:50, 2))
  d$y <- 1000 + rep(stats::rnorm(10, 0, 300), each = 10) +
    rep(stats::rnorm(50, 0, 100), 2) + stats::rnorm(100, 0, 50)
  m <- suppressWarnings(lme4::lmer(y ~ (1 | g) + (1 | id), data = d))
  expect_gt(max(attr(lme4::VarCorr(m)$id, "stddev")), 5)
  expect_true(lefko3:::.identity_link(m))
  expect_equal(lefko3:::.indiv_sd(m, "id"), 0)
  
  ms <- list(size_model = m, size_table = 1)
  class(ms) <- "lefkoMod"
  expect_false(check_fits(ms)$degenerate)
  
  # Logit-scale SDs are still checked
  d$z <- as.integer(d$y > stats::median(d$y))
  b <- suppressWarnings(lme4::glmer(z ~ (1 | g), data = d, family = "binomial"))
  expect_false(lefko3:::.identity_link(b))
})
