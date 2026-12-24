# Results of historicalize3() must not depend on how individuals are named

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

test_that("historicalize3() keeps individuals in order of first appearance", {
  d <- data.frame(id = rep(c("m", "c", "z", "a", "k", "b"), each = 3),
    yr = rep(2001:2003, 6), sz = 1 + (1:18) %% 4)
  h <- quiet(historicalize3(d, individcol = "id", year2col = "yr",
    sizea2col = "sz", reduce = FALSE, quiet = TRUE))
  expect_equal(as.character(unique(h$individ)), unique(d$id))
  
  h2 <- quiet(historicalize3(d[18:1, ], individcol = "id", year2col = "yr",
    sizea2col = "sz", reduce = FALSE, quiet = TRUE))
  expect_equal(as.character(unique(h2$individ)), rev(unique(d$id)))
})

test_that("historicalize3() censors the same rows for any individual names", {
  # All individuals start as absent in a censored year, and some lack 2004
  censored <- function(ids, keep_col = "cens", keep = 1) {
    d <- do.call(rbind, lapply(seq_along(ids), function(k) {
      yr <- 2001:2005
      if (k %% 2 == 0) yr <- yr[-4]
      data.frame(id = ids[k], yr = yr, sz = ifelse(yr == 2001, 0, k),
        cens = as.integer(yr != 2001))
    }))
    d$cens_na <- ifelse(d$cens == 1, NA, 1)
    h <- quiet(historicalize3(d, individcol = "id", year2col = "yr",
      sizea2col = "sz", censorcol = keep_col, censorkeep = keep, censor = TRUE,
      reduce = FALSE, quiet = TRUE))
    data.frame(k = match(h$individ, ids), year2 = h$year2, censor1 = h$censor1,
      censor2 = h$censor2, censor3 = h$censor3)
  }
  
  base <- censored(letters[1:8])
  # Occasion 2001 is censored, so 2002 lacks a usable occasion t-1
  expect_false(any(base$year2 <= 2002))
  expect_setequal(base$k, 1:8)
  for (ids in list(letters[8:1], paste0("p", 1:8), c("q", "w", "e", "r", "t",
      "y", "u", "i"))) {
    expect_equal(censored(ids), base)
    expect_equal(censored(ids, "cens_na", NA)[, 1:2], base[, 1:2])
  }
})
