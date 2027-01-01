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

test_that("juvenile maturity uses its own year effects", {
  sf <- suppressWarnings(sf_create(sizes = c(0, 1, 2, 3),
    stagenames = c("Sdl", "A", "B", "C"), repstatus = c(0, 0, 1, 1),
    obsstatus = rep(1, 4), matstatus = c(0, 1, 1, 1), immstatus = c(1, 0, 0, 0),
    propstatus = c(1, 0, 0, 0), indataset = rep(1, 4), binhalfwidth = rep(0.5, 4)))
  v <- vrm_import(years = 1:3, use.juv = TRUE, dist.fec = "poisson")
  v$dist_frame$dist[14] <- "binom"
  v$vrm_frame$surv[1] <- 1
  v$vrm_frame$obs[1] <- 2
  v$vrm_frame$sizea[1:2] <- c(1, 0.5)
  v$vrm_frame$jsurv[1] <- 1
  v$vrm_frame$jobs[1] <- 1
  v$vrm_frame$jsizea[1] <- 1
  supp <- supplemental(stage3 = "Sdl", stage2 = "rep", stage1 = "all",
    multiplier = 1, type = 3, stageframe = sf, historical = TRUE)
  mat <- function(x) suppressWarnings(as.matrix(flefko3(year = 2,
    stageframe = sf, modelsuite = x, supplement = supp)$U[[1]]))
  
  year_effect <- v
  year_effect$year_frame$jmatst[2] <- -3
  intercept <- v
  intercept$vrm_frame$jmatst[1] <- v$vrm_frame$jmatst[1] - 3
  expect_equal(mat(year_effect), mat(intercept))
  expect_false(isTRUE(all.equal(mat(year_effect), mat(v))))
})

test_that("duplicate supplement rows are still found", {
  x <- lath_ipm()
  expect_warning(flefko2(year = 1989, stageframe = x$stageframe,
    modelsuite = x$vrm, supplement = rbind(x$supplement, x$supplement[1, ])),
    "multiple entries")
})

test_that("juvenile transitions are included in all function-based MPMs", {
  # An unobservable stage in both juveniles and adults
  sf <- suppressWarnings(sf_create(sizes = c(0, 1, 0, 1, 2),
    stagenames = c("J0", "J1", "D", "A1", "A2"), repstatus = c(0, 0, 0, 1, 1),
    obsstatus = c(0, 1, 0, 1, 1), matstatus = c(0, 0, 1, 1, 1),
    immstatus = c(1, 1, 0, 0, 0), propstatus = c(1, 0, 0, 0, 0),
    indataset = rep(1, 5), binhalfwidth = rep(0.5, 5)))
  v <- vrm_import(years = 1:2, use.juv = TRUE, dist.fec = "poisson",
    dist.sizea = "constant")
  v$dist_frame$dist[c(9, 14)] <- "binom"
  v$dist_frame$dist[10] <- "constant"
  v$vrm_frame$surv[1] <- 2
  v$vrm_frame$obs[1] <- 1
  v$vrm_frame$sizea[1] <- v$vrm_frame$jsizea[1] <- 1
  v$vrm_frame$repst[1] <- v$vrm_frame$jrepst[1] <- 1
  v$vrm_frame$jsurv[1] <- 0.7
  v$vrm_frame$jobs[1] <- 0.4
  v$vrm_frame$jmatst[1] <- -0.6
  s <- plogis(0.7)
  o <- plogis(0.4)
  m <- plogis(-0.6)
  # Size and reproduction are constant at 1 here
  expected <- s * c((1 - o) * (1 - m), 0, (1 - o) * m, o * m, o * m)
  supp <- function(hist) supplemental(stage3 = "J0", stage2 = "rep",
    stage1 = if (hist) "all" else NA, multiplier = 1, type = 3, stageframe = sf,
    historical = hist)
  
  U2 <- suppressWarnings(as.matrix(flefko2(year = 1, stageframe = sf,
    modelsuite = v, supplement = supp(FALSE))$U[[1]]))
  expect_equal(unname(U2[c(1, 3:5), 1]), expected[c(1, 3:5)])
  expect_equal(U2[, 1], U2[, 2], ignore_attr = TRUE)
  
  # Juveniles in both occasions of a historical MPM have the same rates
  h <- suppressWarnings(flefko3(year = 1, stageframe = sf, modelsuite = v,
    supplement = supp(TRUE)))
  column <- which(h$hstages$stage_2 == "J1" & h$hstages$stage_1 == "J0")
  rows <- which(h$hstages$stage_1 == "J1")
  expect_equal(unname(as.matrix(h$U[[1]])[rows, column]), unname(U2[, 2]))
  
  # Age-by-stage
  a <- suppressWarnings(aflefko2(year = 1, stageframe = sf, modelsuite = v,
    supplement = supplemental(stage3 = "J0", stage2 = "rep", multiplier = 1,
      type = 3, stageframe = sf, historical = FALSE),
    final_age = 3))
  Ua <- as.matrix(a$U[[1]])
  column <- which(a$agestages$age == a$agestages$age[1] & a$agestages$stage == "J1")
  rows <- which(a$agestages$age == a$agestages$age[1] + 1)
  expect_equal(unname(Ua[rows, column]), unname(U2[, 2]))
  
  # Juvenile stages missing from the dataset must not be estimated
  sf$indataset[1] <- 0
  for (i in 1:2) {
    x <- suppressWarnings(if (i == 1) {
      flefko2(year = 1, stageframe = sf, modelsuite = v, supplement = supp(FALSE))
    } else {
      aflefko2(year = 1, stageframe = sf, modelsuite = v,
        supplement = supp(FALSE), final_age = 3)
    })
    stage <- if (i == 1) x$ahstages$stage else x$agestages$stage
    U <- as.matrix(x$U[[1]])
    expect_true(all(U[, stage == "J0"] == 0))
    expect_true(all(U[stage == "J0", ] == 0))
    expect_gt(sum(U[, stage == "J1"]), 0)
  }
})

test_that("juvenile transitions are 0 if juvenile vital rates were not modeled", {
  sf <- suppressWarnings(sf_create(sizes = c(0, 1, 2, 3),
    stagenames = c("J", "A1", "A2", "A3"), repstatus = c(0, 0, 0, 1),
    obsstatus = rep(1, 4), matstatus = c(0, 1, 1, 1), immstatus = c(1, 0, 0, 0),
    propstatus = c(1, 0, 0, 0), indataset = rep(1, 4),
    binhalfwidth = rep(0.5, 4)))
  # As in modelsearch(), all juvenile models equal 1 if not estimated
  v <- vrm_import(years = 1:2, dist.fec = "poisson", use.juv = TRUE)
  v$dist_frame$dist[8:14] <- "constant"
  v$vrm_frame$surv[1] <- 1
  v$vrm_frame$obs[1] <- v$vrm_frame$repst[1] <- 1
  v$vrm_frame$sizea[1:2] <- c(1, 0.5)
  for (i in c("jsurv", "jobs", "jsizea", "jsizeb", "jsizec", "jrepst", "jmatst")) {
    v$vrm_frame[[i]][1] <- 1
  }
  supp <- function(hist) supplemental(stage3 = c("A1", "J"), stage2 = c("J", "rep"),
    stage1 = if (hist) c("J", "all") else NA, givenrate = c(0.3, NA),
    multiplier = c(NA, 1), type = c(1, 3), stageframe = sf, historical = hist)
  
  U2 <- suppressWarnings(as.matrix(flefko2(year = 1, stageframe = sf,
    modelsuite = v, supplement = supp(FALSE))$U[[1]]))
  expect_equal(unname(U2[, 1]), c(0, 0.3, 0, 0))
  expect_gt(min(colSums(U2)[3:4]), 0)
  
  a <- suppressWarnings(aflefko2(year = 1, stageframe = sf, modelsuite = v,
    supplement = supp(FALSE), final_age = 3))
  juvs <- which(a$agestages$stage == "J")
  expect_lte(max(colSums(as.matrix(a$U[[1]]))[juvs]), 0.3)
  
  h <- suppressWarnings(flefko3(year = 1, stageframe = sf, modelsuite = v,
    supplement = supp(TRUE)))
  column <- which(h$hstages$stage_2 == "J" & h$hstages$stage_1 == "J")
  expect_equal(sum(as.matrix(h$U[[1]])[, column]), 0.3)
})

