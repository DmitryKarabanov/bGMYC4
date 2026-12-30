# K3: checkrates() — guard 0^0, n=0 -> NA, threshold guard, grouping, dat=.
# Reference implementations below are deliberately independent of the package
# helpers: a whole-matrix power + rowSums formulation, and a hand-counted oracle.

ref_lambda <- function(py, pc, t, dat, guard = TRUE) {
  n <- dat[["n"]][[t]]
  S <- dat[["list.s.nod"]][[t]]; M <- dat[["list.i.mat"]][[t]]; x <- dat[["internod"]]
  p <- c(rep(pc, n), py)
  Mp <- M^p                      # row i is raised to p[i] (column-wise recycling)
  if (guard) Mp[M == 0] <- 0     # empty intervals contribute zero rate at any p
  ev <- rowSums(S); den <- as.numeric(Mp %*% x)
  c(ev[n + 1L] / den[n + 1L],
    if (n >= 1L) sum(ev[seq_len(n)]) / sum(den[seq_len(n)]) else NA_real_)
}

small_tree <- function(txt = "((A:0.5,B:0.5):1.5,(C:1,D:1):1);") ape::read.tree(text = txt)

mk_single <- function(tr, P) structure(list(tree = tr, par = P), class = "singlebgmyc")

test_that("checkrates keeps the bgmycrates contract", {
  tr <- small_tree()
  P <- cbind(c(0.5, 1, 2), c(1, 2, 3), c(2, 2, 3), NA_real_)
  r <- checkrates(mk_single(tr, P))
  expect_s3_class(r, "bgmycrates")
  expect_identical(colnames(r),
                   c("p.div", "p.coal", "threshold", "lambda.div", "lambda.coal", "lambda.div.mod"))
  expect_identical(dim(r), c(3L, 6L))
  expect_equal(unname(r[, 6]), unname(r[, 4] * (r[, 3]^r[, 1]) / r[, 3]))
  grDevices::pdf(file = NULL)
  ok <- try({ plot(r); TRUE }, silent = TRUE)
  grDevices::dev.off()
  expect_true(isTRUE(ok))
})

test_that("checkrates matches an independent formula on a deterministic grid", {
  e <- new.env(); data(east10, package = "bGMYC4", envir = e)
  tr <- e$east10[[1]]; dat <- bgmyc.dataprep(tr)
  ts <- unique(as.integer(seq(2, tr$Nnode, length.out = 6)))
  grid <- expand.grid(py = c(0, 0.5, 2), pc = c(0, 1, 3), t = ts)
  P <- cbind(grid$py, grid$pc, grid$t, NA_real_)
  r <- checkrates(mk_single(tr, P), dat = dat)
  ref <- t(vapply(seq_len(nrow(P)),
                  function(i) ref_lambda(P[i, 1], P[i, 2], P[i, 3], dat), numeric(2)))
  expect_equal(unname(r[, 4:5]), unname(ref), tolerance = 1e-8)
  # the grid must actually exercise the 0^0 defect: unguarded differs at p = 0
  ung <- t(vapply(seq_len(nrow(P)),
                  function(i) ref_lambda(P[i, 1], P[i, 2], P[i, 3], dat, guard = FALSE), numeric(2)))
  i0 <- which(P[, 2] == 0)
  expect_true(any(abs(ung[i0, 2] - ref[i0, 2]) /
                    pmax(abs(ref[i0, 2]), abs(ung[i0, 2])) > 1e-6, na.rm = TRUE))
})

test_that("checkrates guards 0^0 at pc = 0 (hand-counted oracle)", {
  tr <- small_tree(); dat <- bgmyc.dataprep(tr)
  t <- which(vapply(dat[["n"]], function(z) is.numeric(z) && length(z) == 1 && z >= 1, logical(1)))[1]
  n <- dat[["n"]][[t]]
  S <- dat[["list.s.nod"]][[t]]; M <- dat[["list.i.mat"]][[t]]; x <- dat[["internod"]]
  Mc <- M[seq_len(n), , drop = FALSE]
  # at pc = 0 the denominator is the sum of waiting times over NON-empty (i, j)
  oracle <- sum(S[seq_len(n), , drop = FALSE]) / sum(rep(x, each = n)[as.vector(Mc) != 0])
  P <- matrix(c(1, 0, t, NA_real_), nrow = 1L)
  got <- unname(checkrates(mk_single(tr, P), dat = dat)[, 5])   # unname: [, j] keeps the column name
  expect_equal(got, oracle, tolerance = 1e-8)
})

test_that("checkrates returns NA for lambda.coal when a threshold has no multi-tip species", {
  tr <- small_tree(); dat <- bgmyc.dataprep(tr)
  L <- length(dat[["internod"]])
  s_row <- numeric(L); s_row[1:2] <- 1
  m_row <- numeric(L); m_row[1] <- 2; m_row[2] <- 1
  dat[["n"]][[2]] <- 0L                                   # constructed edge case
  dat[["list.s.nod"]][[2]] <- matrix(s_row, nrow = 1L)
  dat[["list.i.mat"]][[2]] <- matrix(m_row, nrow = 1L)
  P <- matrix(c(1, 1, 2, NA_real_), nrow = 1L)
  r <- checkrates(mk_single(tr, P), dat = dat)
  expect_true(is.na(r[, 5]))
  expect_equal(unname(r[, 4]), sum(s_row) / sum(m_row * dat[["internod"]]))
})

test_that("checkrates returns NA rows for out-of-range or NA thresholds", {
  tr <- small_tree(); dat <- bgmyc.dataprep(tr)
  P <- rbind(c(1, 1, 1, NA_real_),
             c(1, 1, tr$Nnode + 1, NA_real_),
             c(1, 1, NA_real_, NA_real_))
  r <- checkrates(mk_single(tr, P), dat = dat)
  expect_true(all(is.na(r[, 4:6])))
  expect_identical(unname(r[, 1:3]), unname(P[, 1:3]))
})

test_that("checkrates dat= is single-tree only and validated", {
  tr <- small_tree(); dat <- bgmyc.dataprep(tr)
  P <- cbind(1, 1, 2, NA_real_)
  res <- mk_single(tr, P)
  expect_identical(checkrates(res), checkrates(res, dat = dat))
  pool <- structure(list(res, res), class = "multibgmyc")
  expect_error(checkrates(pool, dat = dat), "single-tree")
  expect_error(checkrates(res, dat = bgmyc.dataprep(small_tree("((A:0.4,B:0.4):1.6,(C:1,D:1):1);"))),
               "does not match")
  expect_error(checkrates(res, dat = list(a = 1)), "bgmyc.dataprep")
  expect_error(checkrates(list()), "singlebgmyc")
})

test_that("checkrates pools trees in tree-then-sample order", {
  tr1 <- small_tree(); tr2 <- small_tree("((A:0.7,B:0.7):1.3,(C:1,D:1):1);")
  P1 <- cbind(1, 1, 2, NA_real_); P2 <- cbind(2, 3, 3, NA_real_)
  r1 <- mk_single(tr1, P1); r2 <- mk_single(tr2, P2)
  rp <- suppressMessages(checkrates(structure(list(r1, r2), class = "multibgmyc")))
  expect_identical(unname(rp[, 1:3]), unname(rbind(P1[, 1:3], P2[, 1:3])))
  expect_equal(unname(rp[1, 4:5]), unname(checkrates(r1)[1, 4:5]))
  expect_equal(unname(rp[2, 4:5]), unname(checkrates(r2)[1, 4:5]))
})

test_that("alphabet fallback agrees with the grouped path", {
  tr <- small_tree(); dat <- bgmyc.dataprep(tr)
  P <- cbind(c(0.5, 1, 2, 0), c(1, 2, 0, 3), c(2, 2, 3, 3), NA_real_)
  f <- getFromNamespace(".cr_tree", "bGMYC4")
  expect_equal(f(P, dat), f(P, dat, cap = 1L), tolerance = 1e-8)   # cap = 1 forces fallback
})
