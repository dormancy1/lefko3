# Results must be given for the correct population and patch, regardless of the
# order in which matrices occur in the MPM

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

order_sf <- function() {
  sf_create(sizes = c(1, 1, 2, 3), stagenames = c("Sdl", "Veg", "SmFlo", "LFlo"),
    repstatus = c(0, 0, 1, 1), obsstatus = rep(1, 4), matstatus = c(0, 1, 1, 1),
    immstatus = c(1, 0, 0, 0), indataset = rep(1, 4), binhalfwidth = rep(0.5, 4))
}

# Matrices do not vary in time, so stochastic results do not depend on sampling
order_matrix <- function(pop, patch) {
  k <- match(pop, c("alpha", "kilo", "mike", "zeta")) + patch / 20
  matrix(c(0, 0.30, 0.10, 0,  0, 0.40, 0.10 + k / 50, 0.10,
    0.2 * k, 0.20, 0.40, 0.20,  0.3 * k, 0.10, 0.20, 0.30 + k / 20), 4)
}

# Years within patches within populations, or patches mixed within years
order_mpm <- function(pops, patches = 1:2, mixed = FALSE) {
  l <- expand.grid(year = 1:3, patch = patches, pop = pops,
    stringsAsFactors = FALSE)
  if (mixed) l <- l[order(l$year, match(l$pop, pops), l$patch), ]
  mats <- lapply(seq_len(nrow(l)), function(i) order_matrix(l$pop[i], l$patch[i]))
  quiet(create_lM(mats, order_sf(), historical = FALSE, poporder = l$pop,
    patchorder = l$patch, yearorder = l$year))
}

# Expected mean matrix for each row in a set of labels; patch 0 is the pop mean
expected_means <- function(labels, patches = 1:2) {
  lapply(seq_len(nrow(labels)), function(i) {
    used <- as.numeric(as.character(labels$patch[i]))
    if (used == 0) used <- patches
    Reduce(`+`, lapply(used, order_matrix, pop = as.character(labels$pop[i]))) /
      length(used)
  })
}

lambda_of <- function(m) max(Re(eigen(as.matrix(m))$values))

orders <- list(sorted = c("alpha", "kilo", "mike", "zeta"),
  unsorted = c("kilo", "alpha", "zeta", "mike"),
  reversed = c("zeta", "mike", "kilo", "alpha"))

test_that("lmean() labels mean matrices correctly", {
  for (o in names(orders)) for (mixed in c(FALSE, TRUE)) {
    m <- quiet(lmean(order_mpm(orders[[o]], mixed = mixed)))
    expect_equal(nrow(m$labels), 12)
    expect_equal(length(m$A), 12)
    expect_equal(lapply(m$A, as.matrix), expected_means(m$labels),
      ignore_attr = TRUE, info = paste(o, mixed))
  }
  
  # Patch names in numeric rather than alphabetical order
  m <- quiet(lmean(order_mpm("alpha", patches = 1:12)))
  expect_equal(lapply(m$A, as.matrix), expected_means(m$labels, 1:12),
    ignore_attr = TRUE)
})

test_that("slambda3() gives results for the correct populations", {
  for (o in names(orders)) for (mixed in c(FALSE, TRUE)) {
    s <- quiet(slambda3(order_mpm(orders[[o]], mixed = mixed), times = 200))
    expected <- log(sapply(expected_means(s), lambda_of))
    expect_equal(s$a, expected, tolerance = 1e-6, info = paste(o, mixed))
  }
})

test_that("projection3() gives results for the correct populations", {
  for (o in names(orders)) for (mixed in c(FALSE, TRUE)) {
    for (stoch in c(FALSE, TRUE)) {
      p <- quiet(projection3(order_mpm(orders[[o]], mixed = mixed), times = 30,
        nreps = 1, stochastic = stoch, integeronly = FALSE))
      growth <- sapply(p$pop_size, function(x) {
        x <- as.numeric(as.matrix(x)[1, ])
        x[31] / x[30]
      })
      expect_equal(growth, sapply(expected_means(p$labels), lambda_of),
        tolerance = 1e-5, info = paste(o, mixed, stoch))
    }
  }
})

test_that("stochastic sensitivities and elasticities have the correct labels", {
  for (o in names(orders)) {
    mpm <- order_mpm(orders[[o]])
    s <- quiet(sensitivity3(mpm, stochastic = TRUE, times = 20))
    e <- quiet(elasticity3(mpm, stochastic = TRUE, times = 20))
    m <- quiet(lmean(mpm))
    expect_equal(paste(s$labels$pop, s$labels$patch),
      paste(m$labels$pop, m$labels$patch))
    expect_equal(paste(e$labels$pop, e$labels$patch),
      paste(m$labels$pop, m$labels$patch))
    expect_equal(length(s$ah_sensmats), nrow(s$labels))
    expect_equal(length(e$ah_elasmats), nrow(e$labels))
  }
})

test_that("sLTRE and SNA-LTRE contributions are labelled correctly", {
  run <- function(pops, sna) {
    # Contributions relative to a population with fixed matrices
    x <- quiet(ltre3(order_mpm(pops), refmats = rep(list(order_matrix("kilo", 1)),
      3), stochastic = TRUE, times = 200, burnin = 100, sna_ltre = sna))
    key <- paste(x$labels$pop, x$labels$patch)
    expect_length(x$cont_mean, length(key))
    stats::setNames(sapply(x$cont_mean, function(m) sum(as.matrix(m))), key)
  }
  for (sna in c(FALSE, TRUE)) {
    base <- run(orders$sorted, sna)
    # The reference itself has no contributions, and better patches have more
    expect_equal(base[["kilo 1"]], 0, tolerance = 1e-8)
    expect_true(base[["alpha 1"]] < 0 & base[["mike 1"]] > 0 &
        base[["zeta 1"]] > base[["mike 1"]])
    for (o in c("unsorted", "reversed")) {
      new <- run(orders[[o]], sna)
      expect_equal(new[names(base)], base, tolerance = 1e-8, info = paste(o, sna))
    }
  }
})
