# tests/testthat/test-partitions.R
mktr_p <- function(n = 12, seed = 7) { set.seed(seed); ape::rcoal(n) }
run_p <- function(tr, m = 400)
  suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = 40, thinning = 10))

test_that("веса суммируются в 1, счётчики дают число выборок", {
  r <- run_p(mktr_p()); p <- bgmyc.partitions(r)
  expect_equal(sum(p$weights), 1, tolerance = 1e-10)
  expect_equal(sum(p$counts), nrow(r$par))
  expect_equal(p$n_samples, nrow(r$par))
})

test_that("матрица конспецифичности восстанавливается из разбиений (одно дерево)", {
  r <- run_p(mktr_p()); p <- bgmyc.partitions(r)
  pm <- unclass(spec.probmat(r))
  expect_equal(max(abs(.partitions_probmat(p) - pm)), 0, tolerance = 1e-10)
})

test_that("среднее число кластеров по весам равно среднему порогу", {
  r <- run_p(mktr_p()); p <- bgmyc.partitions(r)
  k <- apply(p$partitions, 1L, max)
  expect_equal(sum(k * p$weights), mean(r$par[, 3]), tolerance = 1e-10)
})

test_that("sample_index согласован с частотами и разворачивает выборки", {
  r <- run_p(mktr_p()); p <- bgmyc.partitions(r)
  expect_equal(length(p$sample_index), nrow(r$par))
  expect_equal(tabulate(p$sample_index, nbins = p$n_unique), p$counts)
  E <- p$partitions[p$sample_index, , drop = FALSE]
  expect_equal(nrow(E), nrow(r$par))
  # на бинарном дереве без совпадающих высот число кластеров равно порогу
  expect_equal(apply(E, 1L, max), as.integer(r$par[, 3]))
})

test_that("повторный вызов детерминирован", {
  r <- run_p(mktr_p())
  expect_identical(bgmyc.partitions(r), bgmyc.partitions(r))
})

test_that("каноническая нумерация: метки 1..k по первому появлению", {
  r <- run_p(mktr_p()); p <- bgmyc.partitions(r)
  ok <- apply(p$partitions, 1L, function(x) identical(as.integer(x), match(x, unique(x))))
  expect_true(all(ok))
})

test_that("пул: реконструкция матрицы и сумма весов", {
  set.seed(11)
  ts <- lapply(1:3, function(i) ape::rcoal(12)); class(ts) <- "multiPhylo"
  rpool <- suppressMessages(bgmyc.multiphylo(ts, mcmc = 300, burnin = 30,
                                             thinning = 10, cores = 1, seed = 5))
  p <- bgmyc.partitions(rpool)
  expect_equal(sum(p$weights), 1, tolerance = 1e-10)
  expect_equal(p$n_samples, sum(vapply(rpool, function(x) nrow(x$par), integer(1))))
  pm <- unclass(spec.probmat(rpool))
  expect_equal(max(abs(.partitions_probmat(p) - pm)), 0, tolerance = 1e-10)
})

test_that("одинаковые деревья склеиваются в те же строки", {
  tr <- mktr_p()
  set.seed(1); r1 <- suppressMessages(bgmyc.singlephy(tr, mcmc = 100, burnin = 10, thinning = 5))
  set.seed(1); r2 <- suppressMessages(bgmyc.singlephy(tr, mcmc = 100, burnin = 10, thinning = 5))
  p1 <- bgmyc.partitions(r1)
  p2 <- bgmyc.partitions(structure(list(r1, r2), class = "multibgmyc"))
  expect_identical(p2$partitions, p1$partitions)
  expect_equal(p2$weights, p1$weights, tolerance = 1e-10)
  expect_equal(p2$counts, 2L * p1$counts)
})

test_that("порядок типсов в дереве не меняет объект (выравнивание по меткам)", {
  tr <- mktr_p(seed = 3)
  n <- ape::Ntip(tr)
  set.seed(99); ord <- sample(n)
  tr2 <- tr
  tr2$tip.label <- tr$tip.label[ord]
  inv <- match(seq_len(n), ord)
  ii <- tr2$edge[, 2] <= n
  tr2$edge[ii, 2] <- inv[tr2$edge[ii, 2]]
  r1 <- run_p(tr); r2 <- run_p(tr2)
  rpool <- structure(list(r1, r2), class = "multibgmyc")
  p <- bgmyc.partitions(rpool)
  expect_identical(p$tips, tr$tip.label)
  pm <- unclass(spec.probmat(rpool))
  expect_equal(max(abs(.partitions_probmat(p) - pm)), 0, tolerance = 1e-10)
})

test_that("provenance согласован с частотами", {
  r <- run_p(mktr_p()); p <- bgmyc.partitions(r)
  expect_equal(sum(p$provenance$count), p$n_samples)
  expect_equal(as.integer(tapply(p$provenance$count, p$provenance$row, sum)), p$counts)
})
