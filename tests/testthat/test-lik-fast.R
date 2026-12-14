# Tests for the opt-in fast likelihood bgmyc.lik_fast().
# Policy: the default likelihood stays untouched; the fast path must agree with it
# within 1e-8 on the log-likelihood (project tolerance for reordered summation).

data(east10, package = "bGMYC4")
tr_fast  <- east10[[1]]
dat_fast <- bgmyc.dataprep(tr_fast)
tis_fast <- unique(as.integer(round(seq(2, tr_fast$Nnode, length.out = 20))))
sts_fast <- expand.grid(py = c(0.01, 0.3, 1.2), pc = c(0.8, 1.5))

test_that("without a cache the fast likelihood is bit-identical to bgmyc.lik", {
  for (ti in tis_fast) for (i in seq_len(nrow(sts_fast))) {
    p <- c(sts_fast$py[i], sts_fast$pc[i], ti)
    expect_identical(bgmyc.lik_fast(p, dat_fast), bgmyc.lik(p, dat_fast))
  }
})

test_that("with a cache both code paths are exercised and agree", {
  d <- dat_fast
  d$.fastcache <- new.env(parent = emptyenv())
  n_built <- 0L; n_fallback <- 0L
  for (ti in tis_fast) {
    for (i in seq_len(nrow(sts_fast))) {
      p <- c(sts_fast$py[i], sts_fast$pc[i], ti)
      a <- bgmyc.lik(p, d); b <- bgmyc.lik_fast(p, d)
      if (is.finite(a) && is.finite(b)) expect_lt(abs(a - b), 1e-8)
      else expect_identical(a, b)
    }
    entry <- get0(as.character(ti), envir = d$.fastcache, inherits = FALSE)
    expect_true(is.list(entry) || isFALSE(entry))
    if (isFALSE(entry)) {
      n_fallback <- n_fallback + 1L
      p <- c(0.3, 1.0, ti)
      expect_identical(bgmyc.lik_fast(p, d), bgmyc.lik(p, d))
    } else n_built <- n_built + 1L
  }
  expect_gt(n_built, 0L)
  expect_gt(n_fallback, 0L)
})

test_that("n == 0 takes the exact fallback branch", {
  d <- dat_fast
  ti <- 50L
  nr <- nrow(d$list.i.mat[[ti]])          # = n_real + 1, the Yule row is the last one
  # Consistent pure-Yule state: no coalescent processes, so the matrices must keep
  # only the Yule row. Setting n <- 0 alone would leave lambda of length 1 against
  # a multi-row matrix and bgmyc.lik() itself would fail on t(mat_p) %*% lambda.
  d$n[[ti]] <- 0L
  d$list.i.mat[[ti]] <- d$list.i.mat[[ti]][nr, , drop = FALSE]
  d$list.s.nod[[ti]] <- d$list.s.nod[[ti]][nr, , drop = FALSE]
  d$.fastcache <- new.env(parent = emptyenv())
  p <- c(0.3, 1.0, ti)
  expect_true(is.finite(bgmyc.lik(p, d)))
  expect_identical(bgmyc.lik_fast(p, d), bgmyc.lik(p, d))
  expect_false(get0(as.character(ti), envir = d$.fastcache, inherits = FALSE))
})

test_that("invalid thresholds return -Inf identically", {
  d <- dat_fast
  d$.fastcache <- new.env(parent = emptyenv())
  for (ti in c(NA_real_, 1, 0, -3, tr_fast$Nnode + 1L, 1e6)) {
    p <- c(0.3, 1.0, ti)
    expect_identical(bgmyc.lik_fast(p, d), bgmyc.lik(p, d))
  }
})

test_that("the cache is reused and the caller's object is not modified", {
  d <- dat_fast
  d$.fastcache <- new.env(parent = emptyenv())
  p <- c(0.3, 1.0, 100L)
  expect_identical(bgmyc.lik_fast(p, d), bgmyc.lik_fast(p, d))
  expect_length(ls(d$.fastcache), 1L)
  expect_null(dat_fast$.fastcache)
})

test_that("chains agree on parameters and conspecificity; log-posterior within 1e-8", {
  sc <- c(3.410213417155656, 4.273916906120883, 10.818436474120736)
  run <- function(lik) {
    set.seed(42)
    suppressMessages(bgmyc.gibbs(dat_fast, m = 2000, burnin = 0, thinning = 1,
                                 py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr_fast$Nnode,
                                 scale = sc, start = c(0.3, 1, 20), likelihood = lik, prior = bgmyc.prior))
  }
  a <- run(bgmyc.lik); b <- run(bgmyc.lik_fast)
  expect_identical(a$par[, 1:3], b$par[, 1:3])
  expect_identical(a$accept, b$accept)
  expect_lt(max(abs(a$par[, 4] - b$par[, 4])), 1e-8)
  expect_identical(spec.probmat(a), spec.probmat(b))
  expect_null(dat_fast$.fastcache)
})

test_that("multiphylo with the fast likelihood is invariant to the number of cores", {
  skip_on_cran()
  a <- list(mcmc = 200, burnin = 20, thinning = 10, seed = 42,
            likelihood = bgmyc.lik_fast)
  r1 <- suppressMessages(do.call(bgmyc.multiphylo,
                                 c(list(east10[1:2]), a, list(cores = 1))))
  r2 <- suppressMessages(do.call(bgmyc.multiphylo,
                                 c(list(east10[1:2]), a, list(cores = 2))))
  expect_identical(lapply(r1, function(r) r$par), lapply(r2, function(r) r$par))
})
