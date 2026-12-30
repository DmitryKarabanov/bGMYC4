# RNG hygiene of bgmyc.treesample(): the internal set.seed() for pair selection
# must not leak. The caller's .Random.seed is restored bit-for-bit; a session
# without a seed stays seedless, also when the call errors before any draw.

mk_rng_trees <- function(nt = 6, n = 12, seed = 1) {
  set.seed(seed)
  lapply(seq_len(nt), function(i) {
    tr <- ape::rcoal(n)
    tr$tip.label <- paste0("t", seq_len(n))
    tr
  })
}

test_that("treesample restores the caller's RNG state bit-for-bit", {
  trs <- mk_rng_trees()
  set.seed(20261230)
  before <- get(".Random.seed", envir = globalenv())
  invisible(suppressWarnings(
    bgmyc.treesample(trs, thresholds = 0.3, n_pairs = 20)))
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  ## the next draws are the ones the caller would have got anyway
  set.seed(20261230)
  expected <- stats::runif(3)
  set.seed(20261230)
  invisible(suppressWarnings(
    bgmyc.treesample(trs, thresholds = 0.3, n_pairs = 20)))
  expect_identical(stats::runif(3), expected)
})

test_that("an error before any draw leaves a seedless session seedless and quiet", {
  trs <- mk_rng_trees()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  saved <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (had) assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
  if (had) rm(".Random.seed", envir = globalenv())
  
  warns <- character(0)
  msg <- withCallingHandlers(
    tryCatch(bgmyc.treesample(trs[[1L]]),
             error = function(e) conditionMessage(e)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_match(msg, "at least two")
  expect_length(warns, 0)   # old blind rm() warned here
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("a successful call leaves a seedless session seedless", {
  trs <- mk_rng_trees()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  saved <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (had) assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
  if (had) rm(".Random.seed", envir = globalenv())
  invisible(suppressWarnings(
    bgmyc.treesample(trs, thresholds = 0.3, n_pairs = 10)))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("an error with a seed present restores it exactly", {
  trs <- mk_rng_trees()
  set.seed(777)
  before <- get(".Random.seed", envir = globalenv())
  expect_error(bgmyc.treesample(trs[[1L]]), "at least two")
  expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("the guard does not change the diagnostics themselves", {
  trs <- mk_rng_trees()
  z1 <- suppressWarnings(bgmyc.treesample(trs, thresholds = c(0.2, 0.3), n_pairs = 15))
  z2 <- suppressWarnings(bgmyc.treesample(trs, thresholds = c(0.2, 0.3), n_pairs = 15))
  expect_identical(z1, z2)
})
