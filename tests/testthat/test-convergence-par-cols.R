## convergence: clear error for < 4 par columns; extra columns harmless.

test_that("convergence errors clearly when par has fewer than 4 columns", {
  data(east10)
  ch <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 200, burnin = 20,
                                      thinning = 10, nchains = 2, seed = 42))
  ch2 <- ch
  ch2$chains[[1]]$par <- ch2$chains[[1]]$par[, 1:3, drop = FALSE]
  expect_error(bgmyc.convergence(ch2), "at least 4 columns")
})

test_that("convergence tolerates extra par columns (no regression for >= 4)", {
  data(east10)
  ch <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 200, burnin = 20,
                                      thinning = 10, nchains = 2, seed = 42))
  ch5 <- ch
  for (k in seq_along(ch5$chains))
    ch5$chains[[k]]$par <- cbind(ch5$chains[[k]]$par, extra = 0)
  expect_identical(bgmyc.convergence(ch)$summary,
                   bgmyc.convergence(ch5)$summary)
})
