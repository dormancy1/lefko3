# All main effects and interactions in imported vital rate models must be used

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

vrm_example <- function(...) {
  sf <- sf_create(sizes = c(0, 1, 2, 3.5), stagenames = c("SD", "A", "B", "C"),
    repstatus = c(0, 1, 1, 1), obsstatus = c(0, 1, 1, 1),
    matstatus = c(0, 1, 1, 1), immstatus = c(1, 0, 0, 0),
    propstatus = c(1, 0, 0, 0), indataset = c(0, 1, 1, 1),
    binhalfwidth = c(0, 0.5, 0.5, 1))
  supp <- quiet(supplemental(stage3 = c("SD", "SD", "A"),
    stage2 = c("SD", "rep", "rep"), stage1 = c("SD", "mat", "mat"),
    givenrate = c(0.1, NA, NA), multiplier = c(NA, 0.5, 0.5),
    type = c(1, 3, 3), type_t12 = c(1, 1, 1), stageframe = sf,
    historical = TRUE))
  v <- vrm_import(years = 2004:2006, dist.fec = "poisson", ...)
  v$vrm_frame$surv[1] <- 1
  v$vrm_frame$sizea[1] <- 2
  v$vrm_frame$fec[1] <- 0.1
  list(stageframe = sf, supplement = supp, vrm = v)
}

# Total fecundity per stage pair, with different covariate values in each time
fec_by_pair <- function(x, vrm) {
  m <- quiet(flefko3(stageframe = x$stageframe, modelsuite = vrm,
    supplement = x$supplement, reduce = FALSE, density = 1.25,
    annua = c(0.5, 0.3), annub = c(1.1, 0.7), annuc = c(1.7, 1.3),
    inda = c(0.45, 0.2)))
  cols <- which(m$hstages$stage_2 != "SD" & m$hstages$stage_1 != "SD")
  sf <- x$stageframe
  list(fec = unname(colSums(m$F[[1]])[cols]),
    terms = list(size2 = sf$size[match(m$hstages$stage_2[cols], sf$stage)],
      size1 = sf$size[match(m$hstages$stage_1[cols], sf$stage)], repst2 = 1,
      density = 1.25, indcova2 = 0.2, indcova1 = 0.45, annucova2 = 0.3,
      annucova1 = 0.5, annucovb2 = 0.7, annucovb1 = 1.1, annucovc2 = 1.3,
      annucovc1 = 1.7))
}

test_that("annual covariates in imported vital rate models are used", {
  x <- vrm_example(zi = TRUE)
  base <- fec_by_pair(x, x$vrm)
  
  for (e in c("annucova2", "annucova1", "annucovb2", "annucovb1", "annucovc2",
      "annucovc1", "indcova2", "indcova1")) {
    v <- x$vrm
    row <- which(v$vrm_frame$main_effect_1 == e)
    v$vrm_frame$fec[row] <- 0.4
    expect_equal(fec_by_pair(x, v)$fec / base$fec,
      rep(exp(0.4 * base$terms[[e]]), 9), info = e)
    
    v <- x$vrm
    v$vrm_frame$fec_zi[row] <- 0.4
    expect_equal(fec_by_pair(x, v)$fec / base$fec,
      rep(1 - plogis(0.4 * base$terms[[e]]), 9), info = paste("zi", e))
  }
})

test_that("effects are used in imported models with interactions", {
  for (zi in c(TRUE, FALSE)) {
    x <- vrm_example(interactions = TRUE, zi = zi)
    base <- fec_by_pair(x, x$vrm)
    f <- x$vrm$vrm_frame
    
    # Main effects have an empty second term
    pairs <- list(c("annucova2", ""), c("annucovc1", ""), c("indcova1", ""),
      c("size1", "size2"), c("indcova2", "size2"), c("annucova2", "size2"),
      c("annucovb1", "density"), c("annucovc2", "repst2"),
      c("annucova2", "annucovb1"), c("indcova1", "annucovc2"))
    for (p in pairs) {
      row <- which(f$main_effect_1 == p[1] & f$main_effect_2 == p[2])
      expect_length(row, 1)
      v <- x$vrm
      v$vrm_frame$fec[row] <- 0.1
      value <- base$terms[[p[1]]]
      if (p[2] != "") value <- value * base$terms[[p[2]]]
      expect_equal(fec_by_pair(x, v)$fec / base$fec,
        exp(0.1 * rep_len(value, 9)), info = toString(p))
    }
  }
})

test_that("fleslie() uses annual covariates in imported models", {
  v <- vrm_import(years = 2004:2006, zi = TRUE, dist.fec = "poisson")
  v$vrm_frame$surv[1:10] <- c(1, rep(0, 8), 0.1)
  v$vrm_frame$fec[1] <- 0.1
  run <- function(v) quiet(fleslie(modelsuite = v, start_age = 1, last_age = 4,
    fecage_min = 2, annua = 0.3))
  base <- run(v)
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "annucova2"] <- 0.4
  m <- run(v)
  expect_equal(m$F[[1]][1, 2:4] / base$F[[1]][1, 2:4], rep(exp(0.12), 3),
    ignore_attr = TRUE)
})