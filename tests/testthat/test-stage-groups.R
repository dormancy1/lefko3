# Stage groups in supplement tables with a single stage as the proxy

sf <- cyp_stageframe()
quiet <- function(x) suppressWarnings(suppressMessages(x))
rep_stages <- sf$stage[sf$repstatus == 1]
mat_stages <- sf$stage[sf$matstatus == 1]

# Supplements with one row given by stage group, or one row per stage
one_row <- function(stage3, stage2, stage1 = NA, est3, est2, est1 = NA,
  multiplier = 0.5) {
  hist <- !is.na(stage1[1])
  args <- data.frame(stage3, stage2, stage1, est3, est2, est1)
  fixed <- list(stage3 = args$stage3, stage2 = args$stage2,
    eststage3 = args$est3, eststage2 = args$est2,
    givenrate = rep(NA_real_, nrow(args)), multiplier = rep(multiplier, nrow(args)),
    type = rep(1, nrow(args)), stageframe = sf, historical = hist)
  if (hist) {
    fixed$stage1 <- args$stage1
    fixed$eststage1 <- args$est1
    fixed$type_t12 <- rep(1, nrow(args))
  }
  do.call(supplemental, fixed)
}

expect_same_mpm <- function(f, group, stages, touched) {
  a <- quiet(f(supplement = group))
  b <- quiet(f(supplement = stages))
  base <- quiet(f())
  expect_equal(lapply(a$A, as.matrix), lapply(b$A, as.matrix))
  expect_equal(lapply(a$U, as.matrix), lapply(b$U, as.matrix))
  expect_false(isTRUE(all.equal(as.matrix(a$A[[1]]), as.matrix(base$A[[1]]))))
}

test_that("all stages in a group are used in ahistorical MPMs", {
  d <- quiet(cyp_hfv(sf))
  f <- function(...) rlefko2(data = d, stageframe = sf, year = "all",
    stages = c("stage3", "stage2"), size = c("size3added", "size2added"),
    yearcol = "year2", indivcol = "individ", ...)
  
  # In time t
  expect_same_mpm(f, one_row("SL", "rep", est3 = "D", est2 = "Sm"),
    one_row("SL", rep_stages, est3 = "D", est2 = "Sm"))
  # In time t+1
  expect_same_mpm(f, one_row("mat", "SL", est3 = "Sm", est2 = "Sm"),
    one_row(mat_stages, "SL", est3 = "Sm", est2 = "Sm"))
  # In both
  both <- expand.grid(s3 = mat_stages, s2 = rep_stages, stringsAsFactors = FALSE)
  expect_same_mpm(f, one_row("mat", "rep", est3 = "Sm", est2 = "Sm"),
    one_row(both$s3, both$s2, est3 = "Sm", est2 = "Sm"))
})

test_that("all stages in a group are used in historical MPMs", {
  d <- quiet(cyp_hfv(sf))
  f <- function(...) rlefko3(data = d, stageframe = sf, year = "all",
    stages = c("stage3", "stage2", "stage1"),
    size = c("size3added", "size2added", "size1added"), yearcol = "year2",
    indivcol = "individ", reduce = FALSE, ...)
  
  expect_same_mpm(f, one_row("Sm", "SL", "rep", "Sm", "Sm", "Sm"),
    one_row("Sm", "SL", rep_stages, "Sm", "Sm", "Sm"))
  expect_same_mpm(f, one_row("Sm", "mat", "SL", "Sm", "Sm", "Sm"),
    one_row("Sm", mat_stages, "SL", "Sm", "Sm", "Sm"))
  expect_same_mpm(f, one_row("mat", "SL", "SL", "Sm", "Sm", "Sm"),
    one_row(mat_stages, "SL", "SL", "Sm", "Sm", "Sm"))
  
  # A group with the same group as its proxy still matches stage by stage
  expect_same_mpm(f, one_row("mat", "SL", "rep", "mat", "Sm", "Sm"),
    one_row(rep(mat_stages, length(rep_stages)), "SL",
      rep(rep_stages, each = length(mat_stages)),
      rep(mat_stages, length(rep_stages)), "Sm", "Sm"))
})

test_that("different stage groups still cannot be each other's proxies", {
  d <- quiet(cyp_hfv(sf))
  expect_error(quiet(rlefko2(data = d, stageframe = sf, year = "all",
    stages = c("stage3", "stage2"), size = c("size3added", "size2added"),
    supplement = one_row("SL", "rep", est3 = "D", est2 = "mat"),
    yearcol = "year2", indivcol = "individ")), "shorthand")
})
