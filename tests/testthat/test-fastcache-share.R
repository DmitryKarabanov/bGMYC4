# K1a-D: shared threshold-table cache between chains of one tree.
data(east10, package = "bGMYC4")
tr <- east10[[1]]
ctl <- function(dat, m = 300, seed = 1) {
  set.seed(seed)
  suppressMessages(bgmyc.gibbs(dat, m = m, burnin = 0, thinning = 10,
                               py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr$Nnode,
                               scale = c(3.41, 4.27, 10.82), start = c(1, 1, 20),
                               likelihood = bgmyc.lik_fast, prior = bgmyc.prior))
}

test_that("gibbs reuses a pre-attached cache instead of replacing it", {
  dat <- bgmyc.dataprep(tr)
  dat$.fastcache <- new.env(parent = emptyenv())
  invisible(ctl(dat))
  expect_gt(length(ls(dat$.fastcache)), 0L)
})

test_that("without a pre-attached cache the caller's object is untouched", {
  dat <- bgmyc.dataprep(tr)
  invisible(ctl(dat))
  expect_null(dat$.fastcache)
})

test_that("sharing one cache across sequential chains does not change samples", {
  dat <- bgmyc.dataprep(tr); dat$.fastcache <- new.env(parent = emptyenv())
  a1 <- ctl(dat, seed = 1); a2 <- ctl(dat, seed = 2)
  dat2 <- bgmyc.dataprep(tr)
  b1 <- ctl(dat2, seed = 1); b2 <- ctl(dat2, seed = 2)
  expect_identical(a1$par, b1$par); expect_identical(a2$par, b2$par)
  expect_identical(a1$accept, b1$accept); expect_identical(a2$accept, b2$accept)
})
