# Function-based MPMs from imported vital rate models (no model selection)

lath_ipm <- function(bins = 20) {
  sf <- sf_create(sizes = c(0, 100, 0, 1, 7100),
    stagenames = c("Sd", "Sdl", "Dorm", "ipm", "ipm"),
    repstatus = c(0, 0, 0, 1, 1), obsstatus = c(0, 1, 0, 1, 1),
    propstatus = c(1, 0, 0, 0, 0), immstatus = c(1, 1, 0, 0, 0),
    matstatus = c(0, 0, 1, 1, 1), indataset = c(0, 1, 1, 1, 1),
    binhalfwidth = c(0, 100, 0.5, 1, 1), ipmbins = bins, roundsize = 3)
  supp <- supplemental(stage3 = c("Sd", "Sdl", "Sd", "Sdl"),
    stage2 = c("Sd", "Sd", "rep", "rep"), givenrate = c(0.345, 0.054, NA, NA),
    multiplier = c(NA, NA, 0.345, 0.054), type = c(1, 1, 3, 3),
    stageframe = sf, historical = FALSE)
  v <- vrm_import(years = 1988:1990, zi = TRUE, dist.fec = "negbin",
    use.juv = TRUE)
  v$vrm_frame$surv[1:2] <- c(2.32571, 0.00109)
  v$vrm_frame$obs[1] <- 2.230
  v$vrm_frame$sizea[1:2] <- c(164.0695, 0.6211)
  v$vrm_frame$fec[1] <- 1.517
  v$vrm_frame$fec_zi[1:2] <- c(6.252765, -0.007313)
  v$vrm_frame$jsurv[1] <- 1.03
  v$vrm_frame$jobs[1] <- 10.390
  v$vrm_frame$jsizea[1:2] <- c(3.0559, 0.8482)
  v$dist_frame$dist[c(2, 9)] <- "binom"
  v$st_frame[c(3, 7, 10)] <- c(503.6167, 0.2342114, 5.831)
  v$vrm_frame$sizeb[1] <- v$vrm_frame$sizec[1] <- v$vrm_frame$repst[1] <- 1
  v$vrm_frame$jsizeb[1] <- v$vrm_frame$jsizec[1] <- 1
  v$vrm_frame$jrepst[1] <- v$vrm_frame$jmatst[1] <- 1
  list(stageframe = sf, supplement = supp, vrm = v)
}

test_that("flefko2() builds valid matrices from imported vital rate models", {
  x <- lath_ipm()
  m <- flefko2(stageframe = x$stageframe, modelsuite = x$vrm,
    supplement = x$supplement, reduce = FALSE)
  expect_s3_class(m, "lefkoMat")
  expect_length(m$A, 3)
  for (u in m$U) {
    expect_true(all(u >= 0 & u <= 1 + 1e-10))
    expect_true(all(colSums(u) <= 1 + 1e-8))
  }
  expect_true(all(lambda3(m)$lambda > 0))
})

test_that("given rates from the supplement are used exactly", {
  x <- lath_ipm()
  m <- flefko2(stageframe = x$stageframe, modelsuite = x$vrm,
    supplement = x$supplement, reduce = FALSE)
  st <- as.character(m$ahstages$stage)
  expect_equal(m$U[[1]][which(st == "Sdl"), which(st == "Sd")], 0.054)
  expect_equal(m$U[[1]][which(st == "Sd"), which(st == "Sd")], 0.345)
})
