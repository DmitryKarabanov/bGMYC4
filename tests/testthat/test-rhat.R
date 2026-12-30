test_that("Rhat matches posterior (basic + rank-normalized folded)", {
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
    expect_equal(bGMYC4:::.rhat_basic(x), posterior::rhat_basic(x), tolerance = 1e-8, info = nm)
    expect_equal(bGMYC4:::.rhat(x),       posterior::rhat(x),       tolerance = 1e-8, info = nm)
  }
})

test_that("Rhat multi-chain input matches posterior", {
  skip_if_not_installed("posterior")
  set.seed(7)
  m <- cbind(rnorm(500), rnorm(500) + 0.3)
  expect_equal(bGMYC4:::.rhat_basic(m), posterior::rhat_basic(m), tolerance = 1e-8)
  expect_equal(bGMYC4:::.rhat(m),       posterior::rhat(m),       tolerance = 1e-8)
  # Направленная проверка: сдвиг 0.3 после ранг-нормализации даёт лишь ~1.007,
  # поэтому для уверенного ">1" берём хорошо разведённые цепи (сдвиг 2).
  m2 <- cbind(rnorm(500), rnorm(500) + 2)
  expect_gt(bGMYC4:::.rhat(m2), 1.05)
  expect_gt(posterior::rhat(m2), 1.05)
})

test_that("NA/Inf/constant guard matches posterior", {
  skip_if_not_installed("posterior")
  set.seed(11)
  cases <- list(
    clean   = rnorm(200),
    const   = rep(1, 200),
    one_na  = c(rnorm(199), NA),
    one_inf = c(rnorm(199), Inf),
    near    = c(rep(1e10, 199), 1e10 + 1e-6)
  )
  for (nm in names(cases)) {
    expect_equal(bGMYC4:::.should_return_NA(cases[[nm]]),
                 posterior:::should_return_NA(cases[[nm]]), info = nm)
  }
  expect_true(is.na(bGMYC4:::.rhat(c(rnorm(199), NA))))
  expect_true(is.na(posterior::rhat(c(rnorm(199), NA))))
})

test_that("ESS NA/Inf guard matches posterior after fix", {
  skip_if_not_installed("posterior")
  set.seed(11)
  xna  <- c(rnorm(199), NA)
  xinf <- c(rnorm(199), Inf)
  xnc  <- c(rep(1e10, 199), 1e10 + 1e-6)
  # ess_basic (сырой масштаб): страж срабатывает на NA/Inf/почти-константе -> NA
  for (x in list(xna, xinf, xnc)) {
    expect_true(is.na(bGMYC4:::.ess_basic(x)))
    expect_true(is.na(posterior::ess_basic(x)))
  }
  # ess_bulk: NA проходит сквозь z_scale -> NA ...
  expect_true(is.na(bGMYC4:::.ess_bulk(xna)))
  expect_true(is.na(posterior::ess_bulk(xna)))
  # ... но Inf и почти-константу z_scale поглощает в конечные ранги -> конечное
  # число, и здесь мы обязаны совпасть с posterior (не ждать NA).
  for (x in list(xinf, xnc)) {
    expect_false(is.na(bGMYC4:::.ess_bulk(x)))
    expect_equal(bGMYC4:::.ess_bulk(x), posterior::ess_bulk(x), tolerance = 1e-8)
  }
})

test_that("fold_draws matches posterior (pooled median, even-n ties)", {
  skip_if_not_installed("posterior")
  expect_equal(bGMYC4:::.fold_draws(1:10), posterior:::fold_draws(1:10), tolerance = 1e-12)
  set.seed(3); m <- cbind(rnorm(100), rnorm(100) + 1)
  expect_equal(bGMYC4:::.fold_draws(m), posterior:::fold_draws(m), tolerance = 1e-12)
})
