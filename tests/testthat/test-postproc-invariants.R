# tests/testthat/test-postproc-invariants.R
mktree <- function(n = 12, seed = 7) { set.seed(seed); ape::rcoal(n) }
run1 <- function(tr, m = 400)
  suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = 40, thinning = 10))

test_that("сумма вероятностей кластеров равна E[t]", {
  r <- run1(mktree()); sp <- bgmyc.spec(r)
  expect_equal(sum(sp$specprobs$probability), mean(r$par[, 3]), tolerance = 1e-10)
})

test_that("сумма счётчиков кластеров равна сумме порогов", {
  r <- run1(mktree()); sp <- bgmyc.spec(r)
  expect_equal(sum(sp$specprobs$count), sum(as.numeric(r$par[, 3])))
})

test_that("матрица консепцифичности восстанавливается из списка кластеров", {
  r <- run1(mktree())
  sp <- bgmyc.spec(r)$specprobs
  pm <- spec.probmat(r); labs <- rownames(pm)
  P2 <- matrix(0, length(labs), length(labs), dimnames = list(labs, labs))
  cl <- strsplit(sp$cluster, "\t")
  for (k in seq_along(cl)) {
    idx <- cl[[k]]
    P2[idx, idx] <- P2[idx, idx] + sp$probability[k]
  }
  expect_equal(max(abs(P2 - pm)), 0, tolerance = 1e-10)
})

test_that("матрица симметрична, диагональ 1, значения в [0,1]", {
  pm <- spec.probmat(run1(mktree()))
  expect_true(isSymmetric(unclass(pm)))
  expect_equal(unname(diag(pm)), rep(1, nrow(pm)))
  expect_true(all(pm >= 0 & pm <= 1))
})

test_that("инвариант сохраняется при пуле по деревьям", {
  set.seed(11)
  ts <- lapply(1:3, function(i) ape::rcoal(12)); class(ts) <- "multiPhylo"
  r <- suppressMessages(bgmyc.multiphylo(ts, mcmc = 300, burnin = 30,
                                         thinning = 10, cores = 1, seed = 5))
  sp <- bgmyc.spec(r)
  thr <- unlist(lapply(r, function(x) x$par[, 3]), use.names = FALSE)
  expect_equal(sum(sp$specprobs$probability), mean(thr), tolerance = 1e-10)
})
