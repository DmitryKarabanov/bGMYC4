# tests/testthat/test-ball.R
mkp2 <- function(P, w) {
  structure(list(tips = paste0("t", seq_len(ncol(P))), partitions = P,
                 weights = w / sum(w), n_unique = nrow(P)),
            class = "bgmycpartitions")
}

test_that("одно разбиение: радиус 0, масса 1", {
  P <- matrix(c(1L, 1L, 2L, 2L), nrow = 1L)
  p <- mkp2(P, 1); b <- bgmyc.ball(p)
  expect_equal(b$radius, 0)
  expect_equal(b$mass, 1)
  expect_equal(b$n_inside, 1L)
})

test_that("масса не меньше уровня; медиана всегда внутри", {
  set.seed(31)
  P <- t(replicate(8L, sample.int(4L, 30L, replace = TRUE)))
  p <- mkp2(P, runif(8L) + 0.1); m <- bgmyc.median(p); b <- bgmyc.ball(p, m)
  expect_true(b$mass >= 0.95 - 1e-12)
  expect_true(b$inside[m$row])
  expect_equal(m$vi[m$row], 0)
})

test_that("радиус минимален: чуть меньше — масса уже ниже уровня", {
  set.seed(32)
  P <- t(replicate(10L, sample.int(5L, 40L, replace = TRUE)))
  p <- mkp2(P, runif(10L) + 0.05); m <- bgmyc.median(p); b <- bgmyc.ball(p, m)
  expect_true(sum(p$weights[m$vi <= b$radius - 1e-9]) < 0.95)
  o <- order(m$vi); k <- which(cumsum(p$weights[o]) >= 0.95)[1L]
  expect_equal(b$radius, m$vi[o][k], tolerance = 1e-12)
})

test_that("level = 1 включает всё; диапазон кластеров согласован", {
  set.seed(33)
  P <- t(replicate(6L, sample.int(3L, 25L, replace = TRUE)))
  p <- mkp2(P, runif(6L) + 0.1); m <- bgmyc.median(p)
  b <- bgmyc.ball(p, m, level = 1)
  expect_true(all(b$inside))
  expect_equal(b$mass, 1, tolerance = 1e-12)
  expect_equal(b$radius, max(m$vi), tolerance = 1e-12)
  kk <- apply(p$partitions[b$inside, , drop = FALSE], 1L, max)
  expect_equal(b$nclust_range, range(kk))
})

test_that("несовпадение m и p отклоняется", {
  set.seed(34)
  p <- mkp2(t(replicate(5L, sample.int(3L, 20L, replace = TRUE))), rep(1, 5L))
  m <- bgmyc.median(p)
  p2 <- mkp2(t(replicate(4L, sample.int(3L, 20L, replace = TRUE))), rep(1, 4L))
  expect_error(bgmyc.ball(p2, m))
  expect_error(bgmyc.ball(p, m, level = 0))
})

test_that("интеграция с реальной цепью и пулом", {
  set.seed(35); tr <- ape::rcoal(12)
  r <- suppressMessages(bgmyc.singlephy(tr, mcmc = 300, burnin = 30, thinning = 10))
  p <- bgmyc.partitions(r); m <- bgmyc.median(p); b <- bgmyc.ball(p, m)
  expect_true(b$mass >= 0.95 - 1e-12)
  expect_true(b$radius >= 0)
  expect_true(b$n_inside >= 1L && b$n_inside <= p$n_unique)
  expect_true(b$nclust_range[1] >= 2L)
})

test_that("median_mass — вес медианы, а не масса шара", {
  set.seed(36)
  P <- t(replicate(7L, sample.int(4L, 25L, replace = TRUE)))
  p <- mkp2(P, runif(7L) + 0.1); m <- bgmyc.median(p); b <- bgmyc.ball(p, m)
  expect_equal(b$median_mass, p$weights[m$row])
  expect_true(b$median_mass <= b$mass + 1e-12)
  expect_true(b$median_mass > 0 && b$median_mass <= 1)
})

test_that("нулевой радиус при массе медианы 1 — не вырождение", {
  p <- mkp2(matrix(c(1L, 1L, 2L, 2L), nrow = 1L), 1); b <- bgmyc.ball(p)
  expect_equal(b$radius, 0)
  expect_equal(b$median_mass, 1)
})