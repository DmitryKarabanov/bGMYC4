# tests/testthat/test-vi.R
# Внутренняя .vi(): вариация информации в натах, сверка с aricode (Suggests).

test_that("идентичные разбиения дают VI = 0", {
  set.seed(1); a <- sample.int(5, 60, replace = TRUE)
  expect_equal(.vi(a, a), 0)
  expect_equal(.vi(a, a * 7L + 3L), 0)   # переименование меток
})

test_that("синглтоны против одного кластера: VI = log(n)", {
  n <- 60L
  expect_equal(.vi(seq_len(n), rep(1L, n)), log(n), tolerance = 1e-12)
})

test_that("симметрия и инвариантность к переименованию", {
  set.seed(2); a <- sample.int(6, 80, replace = TRUE); b <- sample.int(4, 80, replace = TRUE)
  expect_equal(.vi(a, b), .vi(b, a), tolerance = 1e-12)
  expect_equal(.vi(a, b), .vi(a * 100L + 5L, b * 37L + 11L), tolerance = 1e-12)
})

test_that("NA, пустой ввод и разная длина отклоняются", {
  expect_error(.vi(c(1L, NA), c(1L, 2L)))
  expect_error(.vi(1:3, 1:2))
  expect_error(.vi(integer(0), integer(0)))
})

test_that("character и factor метки эквивалентны integer", {
  set.seed(3); a <- sample.int(4, 50, replace = TRUE); b <- sample.int(3, 50, replace = TRUE)
  expect_equal(.vi(paste0("g", a), paste0("h", b)), .vi(a, b), tolerance = 1e-12)
  expect_equal(.vi(factor(a), factor(b)), .vi(a, b), tolerance = 1e-12)
})

test_that("сверка с aricode: VI и NVI на случайных парах", {
  skip_if_not_installed("aricode")
  set.seed(42)
  for (i in 1:50) {
    n <- sample(5:120, 1)
    a <- sample.int(sample(2:12, 1), n, replace = TRUE)
    b <- sample.int(sample(2:12, 1), n, replace = TRUE)
    H <- aricode::entropy(a, b)
    vi_ref <- 2 * H$UV - H$U - H$V
    expect_equal(.vi(a, b), vi_ref, tolerance = 1e-10)
    if (H$UV > 0)
      expect_equal(.vi(a, b) / H$UV, aricode::NVI(a, b), tolerance = 1e-10)
  }
})

test_that("вложенные разбиения: VI = H(мелкого) - H(крупного)", {
  skip_if_not_installed("aricode")
  set.seed(7); fine <- sample.int(25, 200, replace = TRUE)
  coarse <- (fine - 1L) %/% 5L + 1L
  H <- aricode::entropy(fine, coarse)
  expect_equal(.vi(fine, coarse), H$U - H$V, tolerance = 1e-10)
})

test_that("VI между разбиениями из bgmyc.partitions согласован с aricode", {
  skip_if_not_installed("aricode")
  set.seed(11); tr <- ape::rcoal(12)
  r <- suppressMessages(bgmyc.singlephy(tr, mcmc = 300, burnin = 30, thinning = 10))
  p <- bgmyc.partitions(r)
  if (p$n_unique >= 2L) {
    a <- p$partitions[1, ]; b <- p$partitions[2, ]
    H <- aricode::entropy(a, b)
    expect_equal(.vi(a, b), 2 * H$UV - H$U - H$V, tolerance = 1e-10)
  }
})
