# Regression tests for bootstrap3(): reproducibility, renaming of resampled
# individuals, and factor columns (fixed in lefko3 6.7.4.9002)

test_that("bootstrap3() is reproducible with a seed", {
  d <- cyp_hfv()
  set.seed(1); b1 <- bootstrap3(d, reps = 2)
  set.seed(1); b2 <- bootstrap3(d, reps = 2)
  expect_identical(b1, b2)
  expect_length(b1, 2)
})

test_that("bootstrapped rows match original rows", {
  d <- cyp_hfv()
  d$patchid <- factor(d$patchid)
  key0 <- paste(d$individ, d$year2)
  set.seed(2)
  b <- bootstrap3(d, reps = 2, rename = FALSE)
  for (x in b) {
    m <- match(paste(x$individ, x$year2), key0)
    expect_false(anyNA(m))
    for (cl in c("patchid", "stage2", "stage3", "size2added", "alive3")) {
      expect_equal(as.character(x[[cl]]), as.character(d[[cl]][m]))
    }
    expect_equal(levels(x$patchid), levels(d$patchid))
  }
})

test_that("rename = TRUE gives each resampled copy its own identity", {
  d <- cyp_hfv()
  set.seed(3)
  b <- bootstrap3(d, reps = 2, by_indiv = TRUE, rename = TRUE)
  for (x in b) {
    id <- x$individ
    if (is.factor(id)) {
      expect_true(all(unclass(id) >= 1 & unclass(id) <= nlevels(id)))
    }
    expect_false(anyDuplicated(paste(id, x$year2)) > 0)
    expect_equal(length(unique(as.character(id))),
      length(unique(d$individ)))
  }
})
