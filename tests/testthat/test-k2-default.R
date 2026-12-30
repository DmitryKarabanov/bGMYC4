# K2: the default likelihood is bgmyc.lik_fast (protocol B, preregistered in
# benchmarks/notes/perf_k2_design.md). bgmyc.lik stays the 4.3.x reproduction path.
data(east10, package = "bGMYC4")
tr_k2 <- east10[[1]]
sc_k2 <- c(3.410213417155656, 4.273916906120883, 10.818436474120736)

test_that("K2: all three wrappers default to bgmyc.lik_fast; gibbs has no default", {
  expect_identical(formals(bgmyc.singlephy)$likelihood,  as.name("bgmyc.lik_fast"))
  expect_identical(formals(bgmyc.multiphylo)$likelihood, as.name("bgmyc.lik_fast"))
  expect_identical(formals(bgmyc.chains)$likelihood,     as.name("bgmyc.lik_fast"))
  expect_identical(formals(bgmyc.gibbs)$likelihood, quote(expr = ))
})

test_that("K2: singlephy default == explicit fast; vs lik samples identical, logpost <= 1e-12", {
  run <- function(lik) {
    set.seed(42)
    suppressMessages(bgmyc.singlephy(tr_k2, mcmc = 2000, burnin = 0, thinning = 10,
                                     py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
                                     t1 = 2, t2 = tr_k2$Nnode, scale = sc_k2,
                                     start = c(0.3, 1, 20), likelihood = lik))
  }
  set.seed(42)
  d <- suppressMessages(bgmyc.singlephy(tr_k2, mcmc = 2000, burnin = 0, thinning = 10,
                                        py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
                                        t1 = 2, t2 = tr_k2$Nnode, scale = sc_k2,
                                        start = c(0.3, 1, 20)))
  f <- run(bgmyc.lik_fast); a <- run(bgmyc.lik)
  expect_identical(d$par, f$par)
  expect_identical(d$accept, f$accept)
  expect_identical(d$par[, 1:3], a$par[, 1:3])
  expect_identical(d$accept, a$accept)
  expect_lt(max(abs(d$par[, 4] - a$par[, 4])), 1e-12)
})

test_that("K2: multiphylo default == explicit fast (force path)", {
  a <- list(mcmc = 200, burnin = 20, thinning = 10, seed = 42)
  d <- suppressMessages(do.call(bgmyc.multiphylo, c(list(east10[1:2]), a)))
  f <- suppressMessages(do.call(bgmyc.multiphylo,
                                c(list(east10[1:2]), a, list(likelihood = bgmyc.lik_fast))))
  expect_identical(lapply(d, function(r) r$par),    lapply(f, function(r) r$par))
  expect_identical(lapply(d, function(r) r$accept), lapply(f, function(r) r$accept))
})

test_that("K2: chains default == explicit fast (shared-cache path)", {
  a <- list(mcmc = 200, burnin = 20, thinning = 10, nchains = 2L, seed = 42, cores = 1L)
  d <- suppressMessages(do.call(bgmyc.chains, c(list(tr_k2), a)))
  f <- suppressMessages(do.call(bgmyc.chains,
                                c(list(tr_k2), a, list(likelihood = bgmyc.lik_fast))))
  expect_identical(lapply(d$chains, function(r) r$par), lapply(f$chains, function(r) r$par))
})
