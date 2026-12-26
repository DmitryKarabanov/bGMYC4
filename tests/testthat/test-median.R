# tests/testthat/test-median.R
mkp <- function(P, w) {
  structure(list(tips = paste0("t", seq_len(ncol(P))), partitions = P,
                 weights = w / sum(w), n_unique = nrow(P)),
            class = "bgmycpartitions")
}

test_that("одно разбиение: медоид — оно само", {
  P <- matrix(c(1L, 1L, 2L, 2L), nrow = 1L)
  m <- bgmyc.median(mkp(P, 1))
  expect_equal(m$row, 1L)
  expect_equal(m$probability, 1)
  expect_equal(m$expected_vi, 0)
  expect_true(m$exact)
})

test_that("медоид минимизирует сумму VI (сверка с прямым перебором)", {
  set.seed(5)
  P <- t(replicate(6L, sample.int(4L, 30L, replace = TRUE)))
  p <- mkp(P, runif(6L) + 0.1); w <- p$weights
  m <- bgmyc.median(p)
  f_all <- vapply(seq_len(6L), function(i)
    sum(w * vapply(seq_len(6L), function(j) .vi(P[i, ], P[j, ]), numeric(1))), numeric(1))
  expect_equal(m$expected_vi, min(f_all), tolerance = 1e-10)
  expect_true(m$row %in% which(abs(f_all - min(f_all)) <= 1e-10))
  expect_true(m$exact)
})

test_that("возвращаемое разбиение — строка p$partitions с метками типсов", {
  set.seed(6)
  P <- t(replicate(5L, sample.int(3L, 20L, replace = TRUE)))
  p <- mkp(P, rep(1, 5L))
  m <- bgmyc.median(p)
  expect_identical(unname(m$partition), P[m$row, ])
  expect_identical(names(m$partition), p$tips)
})

test_that("expected_vi = сумма весов × VI до всех; vi неотрицателен", {
  set.seed(7)
  P <- t(replicate(5L, sample.int(3L, 25L, replace = TRUE)))
  p <- mkp(P, runif(5L) + 0.1)
  m <- bgmyc.median(p)
  expect_equal(m$expected_vi, sum(p$weights * m$vi), tolerance = 1e-12)
  expect_true(all(m$vi >= 0))
  expect_equal(length(m$vi), p$n_unique)
})

test_that("top-K ограничивает кандидатов, objective по полному апостериору", {
  set.seed(8)
  P <- t(replicate(40L, sample.int(5L, 30L, replace = TRUE)))
  p <- mkp(P, runif(40L) + 0.01)
  m <- bgmyc.median(p, top = 5L)
  expect_equal(m$candidates, 5L)
  expect_false(m$exact)
  expect_true(m$row %in% order(p$weights, decreasing = TRUE)[1:5])
  expect_equal(m$expected_vi, sum(p$weights * m$vi), tolerance = 1e-12)
  expect_equal(length(m$vi), 40L)
})

test_that("тай-брейк детерминирован: равные строки -> меньший индекс", {
  row <- c(1L, 1L, 2L, 2L, 3L)
  m <- bgmyc.median(mkp(rbind(row, row), c(1, 1)))
  expect_equal(m$row, 1L)
})

test_that("интеграция с bgmyc.partitions; медоид не хуже моды по ожидаемому VI", {
  set.seed(11); tr <- ape::rcoal(12)
  r <- suppressMessages(bgmyc.singlephy(tr, mcmc = 300, burnin = 30, thinning = 10))
  p <- bgmyc.partitions(r)
  m <- bgmyc.median(p)
  expect_identical(names(m$partition), p$tips)
  expect_true(m$n_clusters >= 2L)
  expect_true(m$probability > 0 && m$probability <= 1)
  expect_true(m$expected_vi >= 0)
  mode_row <- which.max(p$weights)
  f_mode <- sum(p$weights * vapply(seq_len(p$n_unique), function(j)
    .vi(p$partitions[mode_row, ], p$partitions[j, ]), numeric(1)))
  expect_true(m$expected_vi <= f_mode + 1e-10)
})

test_that("на одиночном дереве VI-медиана = разбиение при медианном пороге", {
  set.seed(21); tr <- ape::rcoal(15)
  r <- suppressMessages(bgmyc.singlephy(tr, mcmc = 410, burnin = 40, thinning = 10))
  p <- bgmyc.partitions(r); m <- bgmyc.median(p)
  # 37 выборок (нечётно) -> медиана порога единственна; все разбиения вложены,
  # VI = |разность энтропий|, энтропия строго растёт с порогом -> медиана по VI
  expect_equal(m$n_clusters, median(r$par[, 3]))
})

test_that("точный режим: $vi совпадает с независимым оракулом .vi", {
  set.seed(123)
  data(east10)
  res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10)
  p <- bgmyc.partitions(res)
  m <- bgmyc.median(p)
  expect_true(m$exact)
  vi_or <- vapply(seq_len(p$n_unique), function(j)
    bGMYC4:::.vi(unname(m$partition), p$partitions[j, ]), numeric(1))
  expect_equal(m$vi, vi_or, tolerance = 1e-12)
  expect_equal(m$expected_vi, sum(p$weights * vi_or), tolerance = 1e-12)
})
