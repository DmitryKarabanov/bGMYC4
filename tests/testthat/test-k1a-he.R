# K1a-H/E + hygiene: t2 = NULL parity, load-balanced parallel, 5-parameter guard.
data(east10, package = "bGMYC4")
tr <- east10[[1]]; NN <- tr$Nnode

test_that("gibbs accepts t2 = NULL and matches the explicit full range", {
  dat <- bgmyc.dataprep(tr)
  run <- function(t2) {
    set.seed(7)
    suppressMessages(bgmyc.gibbs(dat, m = 300, burnin = 0, thinning = 10,
                                 py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = t2,
                                 scale = c(3.41, 4.27, 10.82), start = c(1, 1, 20),
                                 likelihood = bgmyc.lik_fast, prior = bgmyc.prior))
  }
  a <- run(NULL); b <- run(NN)
  expect_identical(a$par, b$par)
  expect_identical(a$accept, b$accept)
})

test_that("parLapplyLB keeps multiphylo results invariant to the number of cores", {
  skip_on_cran()
  run <- function(cores) suppressMessages(bgmyc.multiphylo(east10[1:2],
                                                           mcmc = 200, burnin = 20, thinning = 10, seed = 42,
                                                           likelihood = bgmyc.lik_fast, cores = cores))
  a <- run(1); b <- run(2)
  expect_identical(lapply(a, function(r) r$par), lapply(b, function(r) r$par))
})

test_that("gmyc.5parameter.lik returns -Inf for invalid thresholds", {
  dat <- bgmyc.dataprep(tr)
  for (ti in c(NA_real_, 1, 0, -3, NN + 1L, 1e6))
    expect_identical(gmyc.5parameter.lik(c(0.3, 1, 1, 1, ti), dat), -Inf)
})

test_that("gmyc.5parameter.lik still works for a valid threshold", {
  dat <- bgmyc.dataprep(tr)
  expect_true(is.finite(gmyc.5parameter.lik(c(0.3, 1, 0.5, 2, 20), dat)))
})
