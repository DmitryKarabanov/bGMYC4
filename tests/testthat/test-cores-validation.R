## Единая валидация cores: multiphylo / chains / median.

test_that(".validate_cores: семантика приведения как в median", {
  expect_identical(bGMYC4:::.validate_cores(1L), 1L)
  expect_identical(bGMYC4:::.validate_cores(2.7), 2L)
  expect_identical(bGMYC4:::.validate_cores(c(4, 8)), 4L)
  expect_identical(bGMYC4:::.validate_cores("4"), 4L)
})

test_that(".validate_cores: невалидные входы отклоняются", {
  for (b in list(0, -1L, NA, NULL))
    expect_error(bGMYC4:::.validate_cores(b), "positive integer")
})

test_that("cores = 0 / -1 / NA / NULL дают явную ошибку во всех трёх точках", {
  data(east10)
  ts <- east10[1:2]
  p <- bgmyc.partitions(suppressMessages(
    bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10, thinning = 10)))
  for (b in list(0, -1L, NA, NULL)) {
    expect_error(suppressMessages(bgmyc.multiphylo(ts, mcmc = 100, burnin = 10,
                                                   thinning = 10, cores = b)), "positive integer")
    expect_error(suppressMessages(bgmyc.chains(east10[[1]], mcmc = 100, burnin = 10,
                                               thinning = 10, nchains = 2, cores = b)), "positive integer")
    expect_error(bgmyc.median(p, cores = b), "positive integer")
  }
})

test_that("chains: cores = 1 и cores = 2 дают идентичные цепи", {
  skip_on_cran()
  data(east10)
  a <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 200, burnin = 20, thinning = 10,
                                     nchains = 2, seed = 42, cores = 1))
  b <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 200, burnin = 20, thinning = 10,
                                     nchains = 2, seed = 42, cores = safe_cores(2)))
  expect_equal(lapply(a$chains, function(r) r$par),
               lapply(b$chains, function(r) r$par))
})
