# Function-based MPMs created for some years and patches must be the same as the
# corresponding matrices created for all years and patches

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Arguments given in ... are used in both cases
expect_same_matrices <- function(f, info, years = c("2004", "2006", "2008"),
  patches = c("B", "C"), ...) {
  
  full <- quiet(f(year = "all", patch = "all", ...))
  chosen <- list(list(year = years[2]), list(patch = patches[2]),
    list(year = years[2:3], patch = patches), list(year = rev(years)),
    list(patch = rev(patches)))
  
  for (i in chosen) {
    m <- quiet(do.call(f, c(utils::modifyList(list(year = "all", patch = "all"), i),
      list(...))))
    rows <- match(paste(m$labels$patch, m$labels$year2),
      paste(full$labels$patch, full$labels$year2))
    label <- paste(info, "-", paste(names(i), sapply(i, toString), collapse = "; "))
    
    expect_false(anyNA(rows), info = label)
    expect_equal(lapply(m$A, as.matrix), lapply(full$A[rows], as.matrix), info = label)
    if (!is.null(i$year)) expect_setequal(as.character(m$labels$year2), i$year)
    if (!is.null(i$patch)) expect_setequal(as.character(m$labels$patch), i$patch)
  }
}

imported <- function(patches = c("A", "B", "C")) {
  v <- vrm_import(years = 2004:2008, patches = patches, groups = 0, zi = TRUE,
    dist.fec = "poisson", use.juv = TRUE)
  v$vrm_frame$surv[c(1, 2, 10)] <- c(0.5, 0.1, 0.1)
  v$vrm_frame$sizea[1:2] <- c(2, 0.6)
  v$vrm_frame$fec[c(1, 2, 10)] <- c(0.3, 0.05, 0.1)
  for (i in c("obs", "sizeb", "sizec", "repst", "jsurv", "jobs", "jsizea",
      "jsizeb", "jsizec", "jrepst", "jmatst")) v$vrm_frame[[i]][1] <- 1
  v$st_frame[3] <- 2
  v$year_frame$surv <- c(0, -0.5, 0.8, 0.3, -0.2)
  v$patch_frame$surv <- c(-0.6, 0.6, 0.2)[seq_along(patches)]
  v
}

sf <- cyp_stageframe()

test_that("vital rate models with a dataset use the chosen years and patches", {
  d <- quiet(cyp_hfv(sf))
  sv <- quiet(glm(alive3 ~ size2added + as.factor(year2) + as.factor(patchid),
    data = d, family = "binomial"))
  sz <- lm(size3added ~ size2added + as.factor(year2),
    data = subset(d, alive3 == 1 & obsstatus3 == 1))
  fc <- glm(feca2 ~ size2added, data = subset(d, repstatus2 == 1),
    family = "poisson")
  pm <- create_pm(name_terms = TRUE)
  used <- c(surv3 = "alive3", size3 = "size3added", size2 = "size2added",
    size1 = "size1added", fec2 = "feca2", patch = "patchid")
  pm$modelparams[match(names(used), pm$mainparams)] <- used
  
  f <- function(...) flefko2(stageframe = sf, data = d, surv_model = sv,
    supplement = cyp_supp2(sf), obs_model = 1, size_model = sz, repst_model = 1,
    fec_model = fc, paramnames = pm, reduce = FALSE, ...)
  expect_same_matrices(f, "flefko2 with data")
  
  # Survival predicted by the model for a chosen year and patch
  m <- quiet(f(year = "2006", patch = "C"))
  to <- which(sf$obsstatus == 1)
  size <- predict(sz, data.frame(size2added = 8, year2 = 2006))
  expect_equal(sum(as.matrix(m$U[[1]])[to, which(sf$stage == "Lg")]),
    unname(predict(sv, data.frame(size2added = 8, year2 = 2006, patchid = "C"),
        type = "response") * diff(pnorm(c(min(sf$sizebin_min[to]),
          max(sf$sizebin_max[to])), size, sigma(sz)))), tolerance = 1e-6)
})

test_that("vrm_input objects use the chosen years and patches", {
  v <- imported()
  expect_same_matrices(function(...) flefko2(stageframe = sf, modelsuite = v,
    supplement = cyp_supp2(sf), reduce = FALSE, ...), "flefko2")
  expect_same_matrices(function(...) flefko3(stageframe = sf, modelsuite = v,
    supplement = cyp_supp3(sf), reduce = FALSE, ...), "flefko3")
  expect_same_matrices(function(...) aflefko2(stageframe = sf, modelsuite = v,
    supplement = cyp_supp2(sf), final_age = 3, continue = TRUE,
    reduce = FALSE, ...), "aflefko2")
  expect_same_matrices(function(...) fleslie(modelsuite = v, start_age = 1,
    last_age = 4, fecage_min = 2, ...), "fleslie")
})

test_that("raw MPMs use the chosen years and patches", {
  d <- quiet(cyp_hfv(sf))
  expect_same_matrices(function(...) rlefko2(data = d, stageframe = sf,
    supplement = cyp_supp2(sf), stages = c("stage3", "stage2"),
    size = c("size3added", "size2added"), yearcol = "year2",
    indivcol = "individ", patchcol = "patchid", ...), "rlefko2")
})

test_that("covariates are matched to the chosen years", {
  v <- imported()
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "indcova2"] <- 0.4
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "indcova1"] <- 0.2
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "annucovb2"] <- -0.3
  f <- function(...) quiet(flefko2(stageframe = sf, modelsuite = v,
    supplement = cyp_supp2(sf), reduce = FALSE, patch = "B", ...))
  x <- c(0.2, 0.9, 1.6, 0.4, 1.1)
  
  # One value per year in the dataset
  full <- f(year = "all", inda = x, annub = rev(x))
  part <- f(year = c("2005", "2008"), inda = x, annub = rev(x))
  expect_equal(part$A, full$A[c(2, 5)])
  
  # Two values are used as one value per year when two years are chosen
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "indcova1"] <- 0
  full <- f(year = "all", inda = x, annub = rev(x))
  part <- f(year = c("2005", "2008"), inda = x[c(2, 5)], annub = rev(x)[c(2, 5)])
  expect_equal(part$A, full$A[c(2, 5)])
})

test_that("years and patches are matched by exact name", {
  v <- imported(c("Smallfield", "Small", "Other"))
  f <- function(...) quiet(flefko2(stageframe = sf, modelsuite = v,
    supplement = cyp_supp2(sf), reduce = FALSE, year = "2005", ...))
  full <- f(patch = "all")
  expect_equal(nrow(full$labels), 3)
  for (i in 1:3) {
    m <- f(patch = v$patch_frame$patches[i])
    expect_equal(as.character(m$labels$patch), v$patch_frame$patches[i])
    expect_equal(m$A, full$A[i])
  }
  expect_error(f(patch = "field"), "Patch")
})
