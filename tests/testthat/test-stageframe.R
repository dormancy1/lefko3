test_that("sf_create() builds a stageframe with one row per stage", {
  sf <- cyp_stageframe()
  expect_s3_class(sf, "stageframe")
  expect_equal(nrow(sf), 11)
  expect_equal(as.character(sf$stage), c("SD", "P1", "P2", "P3", "SL", "D",
    "XSm", "Sm", "Md", "Lg", "XLg"))
  expect_equal(sf$repstatus, c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1))
})

test_that("sf_create() rejects inputs of unequal length", {
  expect_error(sf_create(sizes = c(0, 1, 2), stagenames = c("A", "B"),
    repstatus = c(0, 1, 1), obsstatus = c(1, 1, 1)))
})

test_that("ipmbins expands IPM stages into the requested number of bins", {
  sf <- sf_create(sizes = c(0, 100, 0, 1, 7100),
    stagenames = c("Sd", "Sdl", "Dorm", "ipm", "ipm"),
    repstatus = c(0, 0, 0, 1, 1), obsstatus = c(0, 1, 0, 1, 1),
    propstatus = c(1, 0, 0, 0, 0), immstatus = c(1, 1, 0, 0, 0),
    matstatus = c(0, 0, 1, 1, 1), indataset = c(0, 1, 1, 1, 1),
    binhalfwidth = c(0, 100, 0.5, 1, 1), ipmbins = 20, roundsize = 3)
  expect_equal(nrow(sf), 3 + 20)
  expect_true(all(diff(sf$size[4:23]) > 0))
})
