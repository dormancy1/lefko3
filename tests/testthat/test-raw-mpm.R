test_that("rlefko2() builds valid ahistorical matrices", {
  sf <- cyp_stageframe()
  d <- cyp_hfv(sf)
  m <- rlefko2(data = d, stageframe = sf, year = "all", patch = "all",
    stages = c("stage3", "stage2", "stage1"),
    size = c("size3added", "size2added"), supplement = cyp_supp2(sf),
    yearcol = "year2", patchcol = "patchid", indivcol = "individ")
  expect_s3_class(m, "lefkoMat")
  expect_length(m$A, 15)                     # 5 years x 3 patches
  for (i in seq_along(m$A)) {
    expect_equal(m$A[[i]], m$U[[i]] + m$F[[i]])
    expect_true(all(m$U[[i]] >= 0 & m$U[[i]] <= 1))
    expect_true(all(colSums(m$U[[i]]) <= 1 + 1e-10))  # survival-transitions
    expect_true(all(m$F[[i]] >= 0))
  }
  expect_equal(nrow(m$A[[1]]), nrow(m$ahstages))
})

test_that("rlefko3() builds historical matrices on stage pairs", {
  sf <- cyp_stageframe()
  d <- cyp_hfv(sf)
  m <- rlefko3(data = d, stageframe = sf, year = "all", patch = "all",
    stages = c("stage3", "stage2", "stage1"),
    size = c("size3added", "size2added", "size1added"),
    supplement = cyp_supp3(sf), yearcol = "year2", patchcol = "patchid",
    indivcol = "individ")
  expect_s3_class(m, "lefkoMat")
  # the first year has no observed time t-1 stage, so one fewer per patch
  expect_length(m$A, 12)
  expect_equal(nrow(m$A[[1]]), nrow(m$ahstages)^2)
  expect_true(all(sapply(m$U, function(u) all(colSums(u) <= 1 + 1e-10))))
})
