# Regression tests for actualstage3(): column lengths, frequencies,
# stageindex, and t1_allow = "none" (fixed in lefko3 6.7.4.9002)

check_actualstage <- function(res, d, historical, remove, t1allow) {
  lens <- unique(vapply(unclass(res), length, integer(1)))
  expect_length(lens, 1)
  key <- if (historical) paste(res$year2, res$stage2, res$stage1) else
    paste(res$year2, res$stage2)
  expect_false(anyDuplicated(key) > 0)
  ex <- direct_counts(d, historical, remove, t1allow)
  got <- tapply(res$Freq, key, sum)
  got <- got[got > 0]
  expect_setequal(names(got), names(ex))
  expect_equal(as.numeric(got[names(ex)]), as.numeric(ex))
  pos <- tapply(res$Freq, res$year2, sum) > 0
  expect_equal(as.numeric(tapply(res$actual_prop, res$year2, sum)[pos]),
    rep(1, sum(pos)), tolerance = 1e-10)
}

test_that("actualstage3() counts ahistorical stages correctly", {
  d <- cyp_hfv()
  check_actualstage(actualstage3(d), d, FALSE, "NotAlive", character(0))
})

test_that("actualstage3() counts historical stage pairs correctly", {
  d <- cyp_hfv()
  res <- actualstage3(d, historical = TRUE)
  check_actualstage(res, d, TRUE, "NotAlive", "NotAlive")
  expect_false(all(res$stageindex == 0))
  ah <- actualstage3(d)
  idx_h <- unique(res[, c("stage2", "stageindex")])
  idx_a <- unique(ah[, c("stage2", "stageindex")])
  common <- merge(idx_h, idx_a, by = "stage2")
  expect_equal(common$stageindex.x, common$stageindex.y)
})

test_that("actualstage3() removes stages at t-1 when t1_allow = 'none'", {
  d <- cyp_hfv()
  names_only <- d[, setdiff(names(d), c("stage3index", "stage2index",
    "stage1index"))]
  rm2 <- c("NotAlive", "D")
  check_actualstage(actualstage3(d, historical = TRUE, t1_allow = "none"),
    d, TRUE, "NotAlive", character(0))
  check_actualstage(actualstage3(names_only, historical = TRUE,
    t1_allow = "none"), names_only, TRUE, "NotAlive", character(0))
  check_actualstage(actualstage3(d, historical = TRUE, remove_stage = rm2,
    t1_allow = "none"), d, TRUE, rm2, character(0))
})
