# K1b-1: guarded tabulate fast path, fallback bit-compat, cores invariance.
vi_ref <- function(a, b) {
  n <- length(a); tb <- table(a, b)
  ent <- function(cnt) { cnt <- as.numeric(cnt[cnt > 0]); -sum(cnt * log(cnt)) / n + log(n) }
  max(0, 2 * ent(tb) - ent(rowSums(tb)) - ent(colSums(tb)))
}

test_that(".vi fast path matches the table reference within 1e-10", {
  set.seed(1)
  for (n in c(2L, 5L, 20L, 60L)) for (r in 1:10) {
    a <- sample.int(sample.int(n, 1L), n, replace = TRUE)
    b <- sample.int(sample.int(n, 1L), n, replace = TRUE)
    expect_equal(bGMYC4:::.vi(a, b), vi_ref(a, b), tolerance = 1e-10)
  }
})

test_that(".vi falls back bit-for-bit on non-integer / out-of-range labels", {
  a <- c(1L, 1L, 2L, 2L, 3L); b <- c(1L, 2L, 2L, 3L, 3L)
  cases <- list(list(a + 0, b + 0), list(as.character(a), as.character(b)),
                list(factor(a), factor(b)), list(a + 1000L, b + 1000L),
                list(a - 1L, b - 1L))
  for (cs in cases) expect_identical(bGMYC4:::.vi(cs[[1]], cs[[2]]), vi_ref(cs[[1]], cs[[2]]))
})

test_that(".vi_entropy and .vi match aricode (nats)", {
  skip_if_not_installed("aricode")
  set.seed(2)
  for (n in c(3L, 15L, 50L)) {
    a <- sample.int(sample.int(n, 1L), n, replace = TRUE)
    b <- sample.int(sample.int(n, 1L), n, replace = TRUE)
    H <- aricode::entropy(a, b)   # список: $U=H(a), $V=H(b), $UV=H(a,b), наты
    expect_equal(bGMYC4:::.vi_entropy(a), H$U, tolerance = 1e-10)
    expect_equal(bGMYC4:::.vi(a, b), 2 * H$UV - H$U - H$V, tolerance = 1e-10)
  }
})

test_that("median cores invariance and precomputed-H consistency", {
  data(east10, package = "bGMYC4")
  res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10)
  p <- bgmyc.partitions(res)
  m1 <- bgmyc.median(p)
  m4 <- bgmyc.median(p, cores = safe_cores(4))
  expect_identical(m1, m4)
  vi_direct <- vapply(seq_len(nrow(p$partitions)), function(j)
    bGMYC4:::.vi(p$partitions[m1$row, ], p$partitions[j, ]), numeric(1))
  expect_equal(m1$vi, vi_direct, tolerance = 1e-10)
})
