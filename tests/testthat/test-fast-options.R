# Option guards of bgmyc.lik_fast(): all three options validate identically.
# Invalid or non-positive values fall back to the default (documented);
# a vector takes its first element; valid values are honoured.

cap  <- getFromNamespace(".fast_cap", "bGMYC4")
tmax <- getFromNamespace(".fast_table_max", "bGMYC4")
mmax <- getFromNamespace(".fast_mem_max", "bGMYC4")

test_that("invalid option values fall back to the defaults", {
  op <- options(bgmyc.fast_cap = NULL, bgmyc.fast_table_max = NULL,
                bgmyc.fast_mem_max = NULL)
  on.exit(options(op), add = TRUE)
  defs <- c(cap = cap(), tmax = tmax(), mmax = mmax())
  expect_equal(unname(defs), c(20, 128 * 1024^2, 4096 * 1024^2))
  for (bad in list("abc", NA_real_, NaN, 0, -1)) {
    options(bgmyc.fast_cap = bad, bgmyc.fast_table_max = bad,
            bgmyc.fast_mem_max = bad)
    expect_equal(cap(),  defs[["cap"]])
    expect_equal(tmax(), defs[["tmax"]])
    expect_equal(mmax(), defs[["mmax"]])
  }
  options(bgmyc.fast_cap = NULL, bgmyc.fast_table_max = NULL,
          bgmyc.fast_mem_max = NULL)
  expect_equal(cap(),  defs[["cap"]])
  expect_equal(tmax(), defs[["tmax"]])
  expect_equal(mmax(), defs[["mmax"]])
})

test_that("a vector option takes its first element", {
  op <- options(bgmyc.fast_cap = c(5, 10), bgmyc.fast_table_max = c(123, 456),
                bgmyc.fast_mem_max = c(789, 1011))
  on.exit(options(op), add = TRUE)
  expect_equal(cap(), 5)
  expect_equal(tmax(), 123)
  expect_equal(mmax(), 789)
})

test_that("valid values are honoured", {
  op <- options(bgmyc.fast_cap = 7, bgmyc.fast_table_max = 1234,
                bgmyc.fast_mem_max = 5e6)
  on.exit(options(op), add = TRUE)
  expect_equal(cap(), 7)
  expect_equal(tmax(), 1234)
  expect_equal(mmax(), 5e6)
})

test_that("the fast likelihood survives invalid options and agrees with the reference", {
  e <- new.env(); data(east10, package = "bGMYC4", envir = e)
  d <- bgmyc.dataprep(e$east10[[1]])
  d$.fastcache <- new.env(parent = emptyenv())
  op <- options(bgmyc.fast_cap = "abc", bgmyc.fast_table_max = "abc",
                bgmyc.fast_mem_max = "abc")
  on.exit(options(op), add = TRUE)
  for (ti in c(2L, 26L, 100L, 214L)) {
    p <- c(0.3, 1.2, ti)
    a <- bgmyc.lik(p, d); b <- bgmyc.lik_fast(p, d)
    if (is.finite(a) && is.finite(b)) expect_lt(abs(a - b), 1e-8)
    else expect_identical(a, b)
  }
})
