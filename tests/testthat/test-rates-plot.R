# plot.bgmycrates(): column names instead of positions, axis ranges that widen
# only when the data fall outside, clean exit when nothing is finite.

ylim_of <- getFromNamespace(".rates_ylim", "bGMYC4")

mk_rates <- function(coal, mod) {
  m <- cbind(p.div = 1, p.coal = 1, threshold = 3,
             lambda.div = 1, lambda.coal = coal, lambda.div.mod = mod)
  class(m) <- "bgmycrates"
  m
}

test_that("axis ranges keep the documented defaults when the data are inside", {
  expect_identical(ylim_of(c(0.1, 1, 50), -10, 100), c(-10, 100))
  expect_identical(ylim_of(c(-0.5, 0, 2), -1, 3), c(-1, 3))
})

test_that("axis ranges widen instead of clipping", {
  expect_identical(ylim_of(c(1, 250), -10, 100), c(-10, 250))
  expect_identical(ylim_of(c(-40, 1), -10, 100), c(-40, 100))
  expect_identical(ylim_of(c(-3, 5), -1, 3), c(-3, 5))
})

test_that("non-finite values neither widen nor break the range", {
  expect_identical(ylim_of(c(NA_real_, NaN, Inf, -Inf), -1, 3), c(-1, 3))
  expect_identical(ylim_of(c(NA_real_, 2), -1, 3), c(-1, 3))
  expect_identical(ylim_of(numeric(0), -1, 3), c(-1, 3))
})

test_that("the ratio is unchanged by the switch to column names", {
  e <- new.env(); data(east10, package = "bGMYC4", envir = e)
  set.seed(1)
  res <- suppressMessages(bgmyc.singlephy(e$east10[[1]], mcmc = 300,
                                          burnin = 30, thinning = 10))
  cr <- checkrates(res)
  expect_identical(unname(cr[, "lambda.coal"] / cr[, "lambda.div.mod"]),
                   unname(cr[, 5] / cr[, 6]))
})

test_that("plot survives extreme ratios and exits cleanly when nothing is finite", {
  grDevices::pdf(file = NULL)
  ok <- try({ plot(mk_rates(c(1, 5e3), c(1, 1))); TRUE }, silent = TRUE)
  grDevices::dev.off()
  expect_true(isTRUE(ok))
  expect_message(plot(mk_rates(c(NA_real_, NA_real_), c(1, 1))), "no finite")
})
