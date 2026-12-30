test_that("bgmyc.convergence v2 matches posterior for Rhat and ESS", {
  skip_if_not_installed("posterior")
  set.seed(123); data(east10)
  ch <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 200, burnin = 20,
                                      thinning = 10, nchains = 2, seed = 42))
  conv <- bgmyc.convergence(ch)
  expect_true(all(c("parameter", "Rhat", "Rhat_basic", "ESS_bulk", "ESS_tail",
                    "ESS_basic", "ESS_bulk_min_chain", "accept_mean", "flag")
                  %in% colnames(conv$summary)))
  expect_equal(conv$summary$parameter, c("py", "pc", "threshold", "logpost"))
  # сверка Rhat и ESS_bulk по порогу против posterior на той же матрице цепей
  n <- min(vapply(ch$chains, function(r) nrow(r$par), integer(1)))
  X <- do.call(cbind, lapply(ch$chains, function(r) r$par[seq_len(n), 3]))
  expect_equal(unname(conv$rhat["threshold"]), posterior::rhat(X), tolerance = 1e-8)
  expect_equal(unname(conv$ess_bulk["threshold"]), posterior::ess_bulk(X), tolerance = 1e-8)
})

test_that("bgmyc.convergence v2 adds label-invariant partition quantities", {
  skip_if_not_installed("posterior")
  set.seed(123); data(east10)
  ch <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 200, burnin = 20,
                                      thinning = 10, nchains = 2, seed = 42))
  focal <- ch$chains[[1]]$tree$tip.label[c(1, 5)]
  conv <- bgmyc.convergence(ch, focal_tips = focal)
  expect_true(paste0("size_", focal[1]) %in% conv$summary$parameter)
  expect_true(paste0("singleton_", focal[1]) %in% conv$summary$parameter)
})
