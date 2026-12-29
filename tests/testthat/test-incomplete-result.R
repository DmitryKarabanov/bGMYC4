# Guard against truncated result objects: post-processing needs the `mrca`
# field. Without it every sample would silently collapse to the degenerate
# partition in which every tip is its own lineage (n_unique = 1, 215 clusters,
# two distinct probabilities), which is exactly what this guard replaced.

new_fixture <- function() {
  set.seed(11)
  tr <- ape::rcoal(12)
  res <- suppressMessages(
    bgmyc.singlephy(tr, mcmc = 200, burnin = 40, thinning = 8,
                    py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2))
  bad <- res
  bad$mrca <- NULL
  list(res = res, bad = bad)
}

test_that("post-processing errors on a result without the mrca field", {
  f <- new_fixture()
  for (call in list(
    quote(spec.probmat(f$bad)),
    quote(bgmyc.partitions(f$bad)),
    quote(bgmyc.spec(f$bad))
  )) {
    expect_error(eval(call), "`mrca` field is missing")
  }
})

test_that("the dataprep recipe restores a truncated result bit-for-bit", {
  f <- new_fixture()
  f$bad$mrca <- bgmyc.dataprep(f$bad$tree)$mrca.nodes
  expect_identical(bgmyc.partitions(f$bad)$partitions,
                   bgmyc.partitions(f$res)$partitions)
  expect_identical(bgmyc.partitions(f$bad)$weights,
                   bgmyc.partitions(f$res)$weights)
})

test_that("a pool with one incomplete tree errors, a complete pool does not", {
  f <- new_fixture()
  mp_bad <- list(f$res, f$bad); class(mp_bad) <- "multibgmyc"
  expect_error(spec.probmat(mp_bad),     "`mrca` field is missing")
  expect_error(bgmyc.partitions(mp_bad), "`mrca` field is missing")
  expect_error(bgmyc.spec(mp_bad),       "`mrca` field is missing")
  mp_ok <- list(f$res, f$res); class(mp_ok) <- "multibgmyc"
  expect_s3_class(spec.probmat(mp_ok), "bgmycprobmat")
})

test_that("the mrca-free surface keeps working on a truncated result", {
  f <- new_fixture()
  expect_s3_class(summary(f$bad), "bgmycsummary")
  expect_s3_class(checkrates(f$bad), "bgmycrates")
})
