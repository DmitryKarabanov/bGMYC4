# tests/testthat/test-bgmyc-multiphylo.R
mkts <- function(k = 3, n = 10, seed = 1) {
  set.seed(seed)
  ts <- lapply(seq_len(k), function(i) ape::rcoal(n))
  class(ts) <- "multiPhylo"; ts
}
run <- function(ts, cores = 1, seed = 42)
  suppressMessages(bgmyc.multiphylo(ts, mcmc = 200, burnin = 20,
                                    thinning = 10, cores = cores, seed = seed))

test_that("пул воспроизводим при одном seed", {
  ts <- mkts()
  expect_equal(spec.probmat(run(ts, seed = 42)), spec.probmat(run(ts, seed = 42)))
})

test_that("cores=1 и cores=2 дают идентичный результат", {
  skip_on_cran()                       # кластер процессов на CRAN не поднимаем
  ts <- mkts()
  expect_equal(spec.probmat(run(ts, cores = 1)), spec.probmat(run(ts, cores = 2)))
})

test_that("разные seed дают разные выборки", {
  ts <- mkts()
  a <- run(ts, seed = 1); b <- run(ts, seed = 2)
  expect_false(isTRUE(all.equal(a[[1]]$par, b[[1]]$par)))
})

test_that("возвращается по объекту на дерево, классы верные", {
  a <- run(mkts(k = 3))
  expect_length(a, 3)
  expect_s3_class(a, "multibgmyc")
  expect_s3_class(a[[1]], "singlebgmyc")
})

test_that("деревья с разными наборами меток отклоняются", {
  ts <- mkts(k = 2)
  ts[[2]]$tip.label[1] <- "OTHER_LABEL"
  expect_error(run(ts))
})

test_that("пул предупреждает о неравном числе выборок", {
  a <- run(mkts(k = 2))
  a[[2]]$par <- a[[2]]$par[-1, , drop = FALSE]   # убираем одну выборку
  expect_warning(spec.probmat(a), "unequal")
})
