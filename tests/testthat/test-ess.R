test_that("ESS triple matches posterior", {
  skip_if_not_installed("posterior")
  set.seed(42)
  xs <- list(
    small       = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 2),
    iid         = rnorm(2000),
    ar_pos      = as.numeric(arima.sim(list(ar = 0.7), 2000)),
    ar_neg      = as.numeric(arima.sim(list(ar = -0.5), 2000)),
    binary      = rbinom(2000, 1, 0.3),
    binary_rare = rbinom(2000, 1, 0.02),
    counts      = sample(15:25, 2000, TRUE),
    odd         = rnorm(1001)
  )
  for (nm in names(xs)) {
    x <- xs[[nm]]
    expect_equal(bGMYC4:::.ess_basic(x), posterior::ess_basic(x), tolerance = 1e-8, info = nm)
    expect_equal(bGMYC4:::.ess_bulk(x),  posterior::ess_bulk(x),  tolerance = 1e-8, info = nm)
    expect_equal(bGMYC4:::.ess_tail(x),  posterior::ess_tail(x),  tolerance = 1e-8, info = nm)
  }
})

test_that("ESS edge conventions", {
  skip_if_not_installed("posterior")
  expect_true(is.na(bGMYC4:::.ess_basic(rep(1, 10))))
  expect_equal(bGMYC4:::.ess_basic(c(1,2,3,2,1,2,3,2,1,2)), 5)   # tau = 2 via 1:max_t
  expect_equal(bGMYC4:::.ess_basic(c(1,2,3,2,1,2,3,2,1,2)),
               posterior::ess_basic(c(1,2,3,2,1,2,3,2,1,2)), tolerance = 1e-8)
  b <- rbinom(1000, 1, 0.3)
  expect_equal(bGMYC4:::.ess_bulk(b), bGMYC4:::.ess_basic(b), tolerance = 1e-8)
})

test_that("ESS multi-chain input matches posterior", {
  skip_if_not_installed("posterior")
  set.seed(7)
  m <- cbind(rnorm(500), rnorm(500) + 0.3)
  expect_equal(bGMYC4:::.ess_basic(m), posterior::ess_basic(m), tolerance = 1e-8)
  expect_equal(bGMYC4:::.ess_bulk(m),  posterior::ess_bulk(m),  tolerance = 1e-8)
})
