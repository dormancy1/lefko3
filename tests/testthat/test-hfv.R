test_that("verticalize3() produces one row per individual and year pair", {
  d <- cyp_hfv()
  expect_s3_class(d, "hfvdata")
  expect_true(all(c("individ", "year2", "stage1", "stage2", "stage3",
    "alive2", "alive3", "size2added") %in% names(d)))
  # no individual appears twice in the same year
  expect_false(anyDuplicated(paste(d$individ, d$year2)) > 0)
  expect_true(all(d$year2 %in% 2004:2008))
})

test_that("stages link consecutive years for each individual", {
  d <- cyp_hfv()
  key2 <- paste(d$individ, d$year2)
  nxt <- match(paste(d$individ, d$year2 + 1), key2)
  linked <- !is.na(nxt)
  # stage in time t+1 of one row is stage in time t of the next year's row
  expect_equal(d$stage3[linked], d$stage2[nxt[linked]])
  expect_equal(d$stage2[linked], d$stage1[nxt[linked]])
})

test_that("assigned stages are consistent with the stageframe", {
  sf <- cyp_stageframe()
  d <- cyp_hfv(sf)
  live <- d$alive2 == 1
  expect_true(all(d$stage2[live] %in% as.character(sf$stage)))
  expect_true(all(d$stage2[!live] == "NotAlive"))
})

test_that("historicalize3() matches verticalize3() on the same data", {
  data(cypvert, package = "lefko3", envir = environment())
  sf <- cyp_stageframe()
  h <- historicalize3(data = cypvert, patchidcol = "patch",
    individcol = "plantid", year2col = "year2", sizea2col = "Inf2.2",
    sizea3col = "Inf2.3", sizeb2col = "Inf.2", sizeb3col = "Inf.3",
    sizec2col = "Veg.2", sizec3col = "Veg.3", repstra2col = "Inf.2",
    repstra3col = "Inf.3", repstrb2col = "Inf2.2", repstrb3col = "Inf2.3",
    feca2col = "Pod.2", feca3col = "Pod.3", repstrrel = 2,
    stageassign = sf, stagesize = "sizeadded", censor = FALSE,
    NAas0 = TRUE, NRasRep = TRUE)
  v <- cyp_hfv(sf)
  kv <- paste(v$individ, v$year2)
  kh <- paste(h$individ, h$year2)
  common <- intersect(kv, kh)
  expect_gt(length(common), 250)
  expect_equal(h$stage2[match(common, kh)], v$stage2[match(common, kv)])
  expect_equal(h$stage3[match(common, kh)], v$stage3[match(common, kv)])
})
