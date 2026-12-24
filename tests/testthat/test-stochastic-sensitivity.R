# Stochastic sensitivities and elasticities are compared to independent
# calculations following Tuljapurkar (1990) and Caswell (2001)

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

senselas_sf <- function() {
  sf_create(sizes = c(1, 1, 2, 3), stagenames = c("Sdl", "Veg", "SmFlo", "LFlo"),
    repstatus = c(0, 0, 1, 1), obsstatus = rep(1, 4), matstatus = c(0, 1, 1, 1),
    immstatus = c(1, 0, 0, 0), indataset = rep(1, 4), binhalfwidth = rep(0.5, 4))
}

annual_mats <- list(
  matrix(c(0, 0.5, 0.1, 0,  0, 0.3, 0.4, 0.1,  0.3, 0.1, 0.5, 0.3,  0.5, 0, 0.1,
    0.7), 4),
  matrix(c(0, 0.05, 0, 0,  0, 0.7, 0.05, 0,  1.5, 0.4, 0.3, 0.02,  3, 0.3, 0.3,
    0.2), 4),
  matrix(c(0, 0.2, 0.2, 0,  0, 0.2, 0.1, 0.3,  0, 0.1, 0.2, 0.1,  0.1, 0, 0.4,
    0.4), 4))

# Direct calculation, with matrices sampled randomly with equal probability
direct <- function(mats, times = 40000) {
  set.seed(9)
  s <- sample(length(mats), times, replace = TRUE)
  w <- v <- matrix(0.25, 4, times + 1)
  r <- numeric(times)
  for (i in seq_len(times)) {
    x <- mats[[s[i]]] %*% w[, i]
    r[i] <- sum(x)
    w[, i + 1] <- x / r[i]
  }
  for (i in rev(seq_len(times))) {
    x <- crossprod(mats[[s[i]]], v[, i + 1])
    v[, i] <- x / sum(x)
  }
  sens <- elas <- matrix(0, 4, 4)
  used <- 200:(times - 200)
  for (i in used) {
    a <- outer(v[, i + 1], w[, i]) / (r[i] * sum(v[, i + 1] * w[, i + 1]))
    sens <- sens + a
    elas <- elas + a * mats[[s[i]]]
  }
  list(sens = sens / length(used), elas = elas / length(used))
}

mpm_from <- function(mats, pop, patch, year, ...) {
  quiet(create_lM(mats, senselas_sf(), historical = FALSE, poporder = pop,
    patchorder = patch, yearorder = year, ...))
}

test_that("stochastic sensitivities and elasticities use all annual matrices", {
  mpm <- mpm_from(annual_mats, 1, 1, 1:3)
  truth <- direct(annual_mats)
  s <- quiet(sensitivity3(mpm, stochastic = TRUE, times = 20000, seed = 1))
  e <- quiet(elasticity3(mpm, stochastic = TRUE, times = 20000, seed = 1))
  
  expect_equal(as.matrix(s$ah_sensmats[[1]]), truth$sens, tolerance = 0.03,
    ignore_attr = TRUE)
  expect_equal(as.matrix(e$ah_elasmats[[1]]), truth$elas, tolerance = 0.03,
    ignore_attr = TRUE)
  expect_equal(sum(e$ah_elasmats[[1]]), 1, tolerance = 1e-6)
})

test_that("each patch and population has its own sensitivities and elasticities", {
  other <- lapply(annual_mats, function(m) m[4:1, 4:1] * 0.8 + m * 0.3)
  sets <- list("a 1" = annual_mats, "a 2" = other,
    "b 1" = lapply(annual_mats[3:1], sqrt))
  means <- Map(function(x, y) (x + y) / 2, annual_mats, other)
  truth <- lapply(c(sets, list("a 0" = means, "b 0" = sets[["b 1"]])), direct)
  
  mats <- unlist(sets[c(3, 1, 2)], recursive = FALSE)
  mpm <- mpm_from(mats, rep(c("b", "a", "a"), each = 3), rep(c(1, 1, 2), each = 3),
    rep(1:3, 3))
  for (sparse in c(FALSE, TRUE)) {
    s <- quiet(sensitivity3(mpm, stochastic = TRUE, times = 20000, seed = 1,
      sparse = sparse))
    e <- quiet(elasticity3(mpm, stochastic = TRUE, times = 20000, seed = 1,
      sparse = sparse))
    key <- paste(e$labels$pop, e$labels$patch)
    expect_setequal(key, names(truth))
    for (i in seq_along(key)) {
      expect_equal(as.matrix(s$ah_sensmats[[i]]), truth[[key[i]]]$sens,
        tolerance = 0.03, ignore_attr = TRUE, info = key[i])
      expect_equal(as.matrix(e$ah_elasmats[[i]]), truth[[key[i]]]$elas,
        tolerance = 0.03, ignore_attr = TRUE, info = key[i])
    }
  }
})

test_that("patches lacking some years use only their own matrices", {
  mpm <- mpm_from(annual_mats[c(1, 2, 3, 2, 2)], 1, c(1, 1, 1, 2, 2),
    c(1, 2, 3, 1, 2))
  e <- quiet(elasticity3(mpm, stochastic = TRUE, times = 2000, seed = 1))
  expect_equal(as.matrix(e$ah_elasmats[[2]]), direct(annual_mats[2], 3000)$elas,
    tolerance = 0.01, ignore_attr = TRUE)
})

test_that("historical results do not depend on other patches in the MPM", {
  sf <- quiet(sf_create(sizes = c(0, 100, 13, 127, 3730, 3800, 0),
    stagenames = c("Sd", "Sdl", "VSm", "Sm", "VLa", "Flo", "Dorm"),
    repstatus = c(0, 0, 0, 0, 0, 1, 0), obsstatus = c(0, 1, 1, 1, 1, 1, 0),
    matstatus = c(0, 0, 1, 1, 1, 1, 1), immstatus = c(1, 1, 0, 0, 0, 0, 0),
    propstatus = c(1, 0, 0, 0, 0, 0, 0), indataset = c(0, 1, 1, 1, 1, 1, 1),
    binhalfwidth = c(0, 100, 11, 103, 3500, 3800, 0.5)))
  d <- quiet(verticalize3(lathyrus, noyears = 4, firstyear = 1988,
    patchidcol = "SUBPLOT", individcol = "GENET", blocksize = 9,
    juvcol = "Seedling1988", sizeacol = "Volume88", repstracol = "FCODE88",
    fecacol = "Intactseed88", deadacol = "Dead1988", nonobsacol = "Dormant1988",
    stageassign = sf, stagesize = "sizea", censorcol = "Missing1988",
    censorkeep = NA, censor = TRUE))
  supp <- quiet(supplemental(stage3 = c("Sd", "Sd", "Sdl", "Sdl", "Sd", "Sdl",
    "mat"), stage2 = c("Sd", "Sd", "Sd", "Sd", "rep", "rep", "Sdl"),
    stage1 = c("Sd", "rep", "Sd", "rep", "npr", "npr", "Sd"),
    eststage3 = c(NA, NA, NA, NA, NA, NA, "mat"),
    eststage2 = c(NA, NA, NA, NA, NA, NA, "Sdl"),
    eststage1 = c(NA, NA, NA, NA, NA, NA, "NotAlive"),
    givenrate = c(0.345, 0.345, 0.054, 0.054, NA, NA, NA),
    multiplier = c(NA, NA, NA, NA, 0.345, 0.054, NA),
    type = c(1, 1, 1, 1, 3, 3, 1), type_t12 = c(1, 2, 1, 2, 1, 1, 1),
    stageframe = sf, historical = TRUE))
  make <- function(patches) quiet(rlefko3(data = subset(d, patchid %in% patches),
    stageframe = sf, year = "all", patch = "all",
    stages = c("stage3", "stage2", "stage1"), supplement = supp,
    yearcol = "year2", patchcol = "patchid", indivcol = "individ"))
  
  p <- as.character(sort(unique(d$patchid)))[1:2]
  both <- make(p)
  run <- function(f, m) quiet(f(m, stochastic = TRUE, times = 200, seed = 1))
  s2 <- run(sensitivity3, both)
  e2 <- run(elasticity3, both)
  for (i in 1:2) {
    alone <- make(p[i])
    expect_equal(both$A[both$labels$patch == p[i]], alone$A)
    s1 <- run(sensitivity3, alone)
    e1 <- run(elasticity3, alone)
    expect_equal(s2$h_sensmats[[i]], s1$h_sensmats[[1]], tolerance = 1e-3)
    expect_equal(s2$ah_sensmats[[i]], s1$ah_sensmats[[1]], tolerance = 1e-3)
    expect_equal(e2$h_elasmats[[i]], e1$h_elasmats[[1]], tolerance = 1e-3)
    expect_equal(e2$ah_elasmats[[i]], e1$ah_elasmats[[1]], tolerance = 1e-3)
  }
  
  # Population mean, as a separate MPM holding the mean matrix for each year
  mean_mpm <- both
  yr <- both$labels$year2
  for (el in c("A", "U", "F")) mean_mpm[[el]] <- lapply(unique(yr), function(y)
    Reduce(`+`, both[[el]][yr == y]) / 2)
  mean_mpm$labels <- both$labels[both$labels$patch == p[1], ]
  expect_equal(s2$h_sensmats[[3]], run(sensitivity3, mean_mpm)$h_sensmats[[1]],
    tolerance = 1e-3)
  expect_equal(s2$ah_sensmats[[3]], run(sensitivity3, mean_mpm)$ah_sensmats[[1]],
    tolerance = 1e-3)
})
