# Tests for the fast likelihood bgmyc.lik_fast() — the DEFAULT since K2 (4.4.0).
# Policy: bgmyc.lik() is untouched and remains the documented bit-for-bit 4.3.x
# reproduction path; the fast path must agree with it within 1e-8 on the
# log-likelihood (project tolerance for reordered summation), samples bit-identical.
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
  agree <- function(d) {
    for (ti in tis_fast) for (i in seq_len(nrow(sts_fast))) {
      p <- c(sts_fast$py[i], sts_fast$pc[i], ti)
      a <- bgmyc.lik(p, d); b <- bgmyc.lik_fast(p, d)
      if (is.finite(a) && is.finite(b)) expect_lt(abs(a - b), 1e-8)
      else expect_identical(a, b)
    }
  }
  classify <- function(d) vapply(tis_fast, function(ti) {
    e <- get0(as.character(ti), envir = d$.fastcache, inherits = FALSE)
    expect_true(is.list(e) || isFALSE(e))
    isFALSE(e)
  }, logical(1))
  
  # built path (default ceilings): at least one threshold caches a list
  d1 <- dat_fast; d1$.fastcache <- new.env(parent = emptyenv())
  agree(d1)
  expect_gt(sum(!classify(d1)), 0L)
  
  # fallback path, independent of the alphabet cap: a 1-byte per-table ceiling
  # makes every threshold ineligible; entries memoise FALSE and agree exactly.
  force_fallback <- function() {
    op <- options(bgmyc.fast_table_max = 1)
    on.exit(options(op), add = TRUE)
    d <- dat_fast; d$.fastcache <- new.env(parent = emptyenv())
    agree(d)
    classify(d)
  }
  fb <- force_fallback()
  expect_true(all(fb))
  expect_gt(sum(fb), 0L)
})

test_that("n == 0 takes the exact fallback branch", {
  d <- dat_fast
  ti <- 50L
  nr <- nrow(d$list.i.mat[[ti]])          # = n_real + 1, the Yule row is the last one
  # Consistent pure-Yule state: no coalescent processes, so the matrices keep
  # only the Yule row. Setting n <- 0 alone would leave lambda of length 1
  # against a multi-row matrix and bgmyc.lik() itself would fail.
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
  expect_length(ls(d$.fastcache), 1L)     # bookkeeping lives in .meta, invisible to ls()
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
  a <- list(mcmc = 200, burnin = 20, thinning = 10, seed = 42, likelihood = bgmyc.lik_fast)
  r1 <- suppressMessages(do.call(bgmyc.multiphylo, c(list(east10[1:2]), a, list(cores = 1))))
  r2 <- suppressMessages(do.call(bgmyc.multiphylo, c(list(east10[1:2]), a, list(cores = 2))))
  expect_identical(lapply(r1, function(r) r$par), lapply(r2, function(r) r$par))
})

# ---- K1b-3 ------------------------------------------------------------------
test_that("K1b-3 ML invariant: num_c + num_y == Nnode and sum(b*x) == Nnode", {
  set.seed(3)
  tr <- ape::rcoal(80)
  dat <- bgmyc.dataprep(tr)
  NN <- tr$Nnode
  x <- dat$internod
  for (ti in c(2L, 5L, 20L)) {
    if (ti > length(dat$n)) next
    n <- dat$n[[ti]]
    sn <- dat$list.s.nod[[ti]]
    num_c <- sum(sn[seq_len(n), , drop = FALSE])
    num_y <- sum(sn[n + 1L, ])
    expect_equal(num_c + num_y, NN)                    # exact integer identity
    tb <- bGMYC4:::.fast_build(dat, ti)
    if (isFALSE(tb)) next                              # ineligible: counts already checked
    params <- c(0.5, 1.0, ti)
    pvc <- tb$vc^params[2]; pvc[tb$vc == 0] <- 0
    cs <- as.numeric(crossprod(tb$cnt, pvc))
    pvy <- tb$vy^params[1]; pvy[tb$vy == 0] <- 0
    last <- pvy[tb$iy]
    b <- (tb$num_c / sum(cs * x)) * cs + (tb$num_y / sum(last * x)) * last
    expect_equal(sum(b * x), as.numeric(NN), tolerance = 1e-8)
    expect_equal(tb$num_c + tb$num_y, NN)
  }
})

test_that("K1b-3 total ceiling refuses new tables and stays bounded", {
  lim <- 300000
  run <- function() {
    op <- options(bgmyc.fast_mem_max = lim, bgmyc.fast_table_max = 64 * 1024^2)
    on.exit(options(op), add = TRUE)
    d <- dat_fast; d$.fastcache <- new.env(parent = emptyenv())
    for (ti in tis_fast) for (i in seq_len(nrow(sts_fast))) {
      p <- c(sts_fast$py[i], sts_fast$pc[i], ti)
      a <- bgmyc.lik(p, d); b <- bgmyc.lik_fast(p, d)
      if (is.finite(a) && is.finite(b)) expect_lt(abs(a - b), 1e-8) else expect_identical(a, b)
    }
    bGMYC4:::.cache_bytes(d$.fastcache)
  }
  by <- run()
  expect_gt(by, 0)
  expect_lte(by, lim)
})

test_that("K1b-3 cap option changes eligibility but not the answer", {
  run <- function(cap) {
    op <- options(bgmyc.fast_cap = cap); on.exit(options(op), add = TRUE)
    d <- dat_fast; d$.fastcache <- new.env(parent = emptyenv())
    for (ti in tis_fast) {
      p <- c(0.3, 1.2, ti)
      a <- bgmyc.lik(p, d); b <- bgmyc.lik_fast(p, d)
      if (is.finite(a) && is.finite(b)) expect_lt(abs(a - b), 1e-8) else expect_identical(a, b)
    }
    sum(vapply(tis_fast, function(ti)
      isFALSE(get0(as.character(ti), envir = d$.fastcache, inherits = FALSE)), logical(1)))
  }
  expect_gt(run(2), run(1000))
})

test_that(".fast_build refuses key spaces beyond 32-bit integer range (R1)", {
  N <- 46341L
  expect_gt(N^2, .Machine$integer.max)          # 2147488281 > 2147483647
  expect_lt((N - 1L)^2, .Machine$integer.max)   # граница снизу
  mat <- rbind(seq_len(N), rep(0L, N))
  dat <- list(n = list(1L),
              list.i.mat = list(mat),
              list.s.nod = list(matrix(1L, nrow = 2L, ncol = N)))
  old <- options(bgmyc.fast_cap = 1e6, bgmyc.fast_table_max = 1e12)
  on.exit(options(old), add = TRUE)
  expect_silent(res <- bGMYC4:::.fast_build(dat, 1L))
  expect_false(res)
})
