# Density dependent projections compared against direct calculations in R

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

dd_sf <- quiet(sf_create(sizes = c(0, 1, 2), stagenames = c("SD", "V", "FL"),
  repstatus = c(0, 0, 1), obsstatus = c(0, 1, 1), matstatus = c(0, 1, 1),
  immstatus = c(1, 0, 0), propstatus = c(1, 0, 0), indataset = c(0, 1, 1),
  binhalfwidth = rep(0.5, 3)))

# Projects with Ricker density dependence, given matrix cells to alter
direct_projection <- function(A, U, cells, alpha, beta, type, start, times) {
  output <- start
  for (i in seq_len(times)) {
    current <- A
    surv <- colSums(U)
    N <- sum(start)
    for (j in seq_len(nrow(cells))) {
      row <- cells[j, 1]
      col <- cells[j, 2]
      element <- current[row, col] * alpha * exp(-beta * N)
      if (type == 1) {
        others <- surv[col] - current[row, col]
        element <- min(element, max(1 - others, 0))
        surv[col] <- others + element
      }
      current[row, col] <- element
    }
    start <- as.vector(current %*% start)
    output <- cbind(output, start)
  }
  return(unname(output))
}

dd_ahstages <- cbind(stage_id = 1:3, as.data.frame(dd_sf))
dd_ahstages$alive <- 1
dd_ahstages$almostborn <- 0

# Age-by-stage MPM with 3 ages and 3 stages, and survival at the last age
ages <- rep(1:3, each = 3)
stages <- rep(c("SD", "V", "FL"), 3)
one_U <- matrix(c(0.1, 0.4, 0, 0, 0.5, 0.2, 0, 0.3, 0.4), 3)
age_U <- age_F <- matrix(0, 9, 9)
for (i in 1:3) age_U[ages == min(i + 1, 3), ages == i] <- one_U
age_F[1, stages == "FL"] <- 20
age_mpm <- list(A = list(age_U + age_F), U = list(age_U), F = list(age_F),
  hstages = NA, agestages = data.frame(stage_id = rep(1:3, 3), stage = stages,
    age = ages), ahstages = dd_ahstages, labels = data.frame(pop = 1, patch = 1,
    year2 = 1), dataqc = c(NA, NA))
class(age_mpm) <- "lefkoMat"
sparse_mpm <- function(mpm) {
  for (i in c("A", "U", "F")) mpm[[i]][[1]] <- as(as(mpm[[i]][[1]],
    "generalMatrix"), "CsparseMatrix")
  return(mpm)
}

run_dd <- function(mpm, density, ...) {
  quiet(projection3(mpm, times = 5, density = density, substoch = 2,
    start_vec = rep(10, 9), quiet = TRUE, ...))$projection[[1]][[1]]
}

test_that("age-by-stage density dependence acts on the correct elements", {
  fec_dd <- quiet(density_input(age_mpm, stage3 = "SD", stage2 = "FL",
    alpha = 0.5, beta = 0.001, type = 2))
  fec_cells <- cbind(1, which(stages == "FL"))
  expect_equal(fec_dd$age2, 1:3)
  
  # Survival elements include those of the last age
  surv_dd <- quiet(density_input(age_mpm, stage3 = rep("FL", 3),
    stage2 = rep("V", 3), age2 = 1:3, alpha = 4, beta = 0.001, type = 1))
  surv_cells <- cbind(c(6, 9, 9), c(2, 5, 8))
  expect_equal(nrow(surv_dd), 3)
  
  A <- age_mpm$A[[1]]
  U <- age_mpm$U[[1]]
  for (mpm in list(age_mpm, sparse_mpm(age_mpm))) {
    expect_equal(unname(run_dd(mpm, fec_dd)), direct_projection(A, U, fec_cells,
      0.5, 0.001, 2, rep(10, 9), 5))
    expect_equal(unname(run_dd(mpm, surv_dd)), direct_projection(A, U,
      surv_cells, 4, 0.001, 1, rep(10, 9), 5))
  }
})

test_that("substoch = 2 caps survival, excluding fecundity", {
  # Column FL has survival of 0.7, and fecundity of 20
  cap_dd <- quiet(density_input(age_mpm, stage3 = "FL", stage2 = "FL", age2 = 1L,
    alpha = 2, beta = 0, type = 1))
  start <- rep(0, 9)
  start[3] <- 100
  for (mpm in list(age_mpm, sparse_mpm(age_mpm))) {
    N <- quiet(projection3(mpm, times = 1, density = cap_dd, substoch = 2,
      start_vec = start, quiet = TRUE))$projection[[1]][[1]][, 2]
    expect_equal(N[4:6], c(0, 30, 70))
    expect_equal(N[1], 2000)
  }
  
  low_dd <- quiet(density_input(age_mpm, stage3 = "FL", stage2 = "FL", age2 = 1L,
    alpha = 1.5, beta = 0, type = 1))
  N <- quiet(projection3(age_mpm, times = 1, density = low_dd, substoch = 2,
    start_vec = start, quiet = TRUE))$projection[[1]][[1]][, 2]
  expect_equal(N[4:6], c(0, 30, 60))
})
