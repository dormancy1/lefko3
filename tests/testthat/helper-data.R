# Shared test data: Cypripedium candidum, built as in the package examples.
# Helper files are sourced before the tests, so objects defined here are
# available in every test file.

cyp_stageframe <- function() {
  sf_create(sizes = c(0, 0, 0, 0, 0, 0, 1, 2.5, 4.5, 8, 17.5),
    stagenames = c("SD", "P1", "P2", "P3", "SL", "D", "XSm", "Sm", "Md", "Lg",
      "XLg"),
    repstatus = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
    obsstatus = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
    matstatus = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1),
    immstatus = c(0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0),
    propstatus = c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    indataset = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1),
    binhalfwidth = c(0, 0, 0, 0, 0, 0.5, 0.5, 1, 1, 2.5, 7))
}

cyp_hfv <- function(stageframe = cyp_stageframe()) {
  data(cypdata, package = "lefko3", envir = environment())
  verticalize3(data = cypdata, noyears = 6, firstyear = 2004,
    patchidcol = "patch", individcol = "plantid", blocksize = 4,
    sizeacol = "Inf2.04", sizebcol = "Inf.04", sizeccol = "Veg.04",
    repstracol = "Inf.04", repstrbcol = "Inf2.04", fecacol = "Pod.04",
    stageassign = stageframe, stagesize = "sizeadded", NAas0 = TRUE,
    NRasRep = TRUE)
}

cyp_supp2 <- function(stageframe = cyp_stageframe()) {
  supplemental(stage3 = c("SD", "P1", "P2", "P3", "SL", "D", "XSm", "Sm", "SD",
      "P1"),
    stage2 = c("SD", "SD", "P1", "P2", "P3", "SL", "SL", "SL", "rep", "rep"),
    eststage3 = c(NA, NA, NA, NA, NA, "D", "XSm", "Sm", NA, NA),
    eststage2 = c(NA, NA, NA, NA, NA, "XSm", "XSm", "XSm", NA, NA),
    givenrate = c(0.10, 0.20, 0.20, 0.20, 0.25, NA, NA, NA, NA, NA),
    multiplier = c(NA, NA, NA, NA, NA, NA, NA, NA, 0.5, 0.5),
    type = c(1, 1, 1, 1, 1, 1, 1, 1, 3, 3),
    stageframe = stageframe, historical = FALSE)
}

cyp_supp3 <- function(stageframe = cyp_stageframe()) {
  supplemental(stage3 = c("SD", "SD", "P1", "P1", "P2", "P3", "SL", "D", "XSm",
      "Sm", "D", "XSm", "Sm", "mat", "mat", "mat", "SD", "P1"),
    stage2 = c("SD", "SD", "SD", "SD", "P1", "P2", "P3", "SL", "SL", "SL",
      "SL", "SL", "SL", "D", "XSm", "Sm", "rep", "rep"),
    stage1 = c("SD", "rep", "SD", "rep", "SD", "P1", "P2", "P3", "P3", "P3",
      "SL", "SL", "SL", "SL", "SL", "SL", "mat", "mat"),
    eststage3 = c(NA, NA, NA, NA, NA, NA, NA, "D", "XSm", "Sm", "D", "XSm",
      "Sm", "mat", "mat", "mat", NA, NA),
    eststage2 = c(NA, NA, NA, NA, NA, NA, NA, "XSm", "XSm", "XSm", "XSm", "XSm",
      "XSm", "D", "XSm", "Sm", NA, NA),
    eststage1 = c(NA, NA, NA, NA, NA, NA, NA, "XSm", "XSm", "XSm", "XSm", "XSm",
      "XSm", "XSm", "XSm", "XSm", NA, NA),
    givenrate = c(0.10, 0.10, 0.20, 0.20, 0.20, 0.20, 0.25, NA, NA, NA, NA, NA,
      NA, NA, NA, NA, NA, NA),
    multiplier = c(NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA,
      NA, 0.5, 0.5),
    type = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 3),
    type_t12 = c(1, 2, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
    stageframe = stageframe, historical = TRUE)
}

# Expected frequencies of stage pairs, counted directly from hfv data, for
# checking actualstage3(). The final year's time-t stages come from stage3.
direct_counts <- function(d, historical, remove, t1allow) {
  y <- d$year2
  last <- max(y)
  s2 <- c(d$stage2, d$stage3[y == last])
  s1 <- c(d$stage1, d$stage2[y == last])
  yr <- c(y, rep(last + 1, sum(y == last)))
  keep <- !(s2 %in% remove)
  if (historical) keep <- keep & !(s1 %in% setdiff(remove, t1allow))
  key <- if (historical) paste(yr, s2, s1)[keep] else paste(yr, s2)[keep]
  table(key)
}
