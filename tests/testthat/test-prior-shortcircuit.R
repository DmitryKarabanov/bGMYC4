# K1a-C: prior short-circuit in bgmyc.gibbs (bit-identical, RNG order kept).
data(east10, package = "bGMYC4")
tr <- east10[[1]]; dat <- bgmyc.dataprep(tr); NN <- tr$Nnode
st <- c(1, 1, round(NN * 0.35))
base <- list(m = 200, burnin = 0, thinning = 1, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
             t1 = 2, t2 = NN, scale = c(3.41, 4.27, 10.82), start = st)

test_that("prior endpoints are included (dunif includes bounds)", {
  expect_true(is.finite(bgmyc.prior(c(1, 1, 2),  0, 1.5, 0, 2, 2, NN)))
  expect_true(is.finite(bgmyc.prior(c(1, 1, NN), 0, 1.5, 0, 2, 2, NN)))
})

test_that("prior = -Inf short-circuits likelihood (called only at init)", {
  e <- new.env(parent = emptyenv()); e$n <- 0L
  lik <- function(p, d) { e$n <- e$n + 1L; bgmyc.lik_fast(p, d) }
  pr <- function(params, ...) if (identical(params, st)) 0 else -Inf
  set.seed(1)
  out <- suppressMessages(do.call(bgmyc.gibbs, c(list(data = dat, likelihood = lik, prior = pr), base)))
  expect_equal(e$n, 1L)
  expect_true(all(out$accept[1:2] == 0))
  expect_true(all(out$par[, 1] == st[1]))
})

test_that("custom prior NaN is NOT short-circuited (reject via NaN guard)", {
  pr <- function(params, ...) if (identical(params, st)) 0 else NaN
  set.seed(1)
  out <- suppressMessages(do.call(bgmyc.gibbs, c(list(data = dat, likelihood = bgmyc.lik_fast, prior = pr), base)))
  expect_true(all(out$accept[1:2] == 0))
})

test_that("custom prior +Inf is NOT short-circuited (likelihood still evaluated)", {
  e <- new.env(parent = emptyenv()); e$n <- 0L
  lik <- function(p, d) { e$n <- e$n + 1L; bgmyc.lik_fast(p, d) }
  pr <- function(params, ...) if (identical(params, st)) 0 else Inf
  set.seed(1)
  out <- suppressMessages(do.call(bgmyc.gibbs, c(list(data = dat, likelihood = lik, prior = pr), base)))
  expect_gt(e$n, 1L)
  expect_gt(sum(out$accept), 0)
})

test_that("prior = -Inf with shape<1 (dgamma overflow path) stays clean", {
  b2 <- base; b2$scale <- c(0.5, 0.5, 5)
  pr <- function(params, ...) if (identical(params, st)) 0 else -Inf
  set.seed(1)
  out <- suppressMessages(do.call(bgmyc.gibbs, c(list(data = dat, likelihood = bgmyc.lik_fast, prior = pr), b2)))
  expect_true(all(out$accept[1:2] == 0))
})

test_that("narrow t-range runs; thresholds stay within prior", {
  b3 <- base; b3$t1 <- 2; b3$t2 <- 4; b3$start <- c(1, 1, 3)
  set.seed(1)
  out <- suppressMessages(do.call(bgmyc.gibbs, c(list(data = dat, likelihood = bgmyc.lik_fast, prior = bgmyc.prior), b3)))
  expect_true(all(out$par[, 3] >= 2 & out$par[, 3] <= 4))
})
