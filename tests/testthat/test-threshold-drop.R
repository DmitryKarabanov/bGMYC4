## Honest threshold-drop handling: probmat/spec warn, partitions errors.

test_that("spec.probmat warns with dropped count and renormalizes", {
  data(east10)
  r <- suppressMessages(
    bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10))
  r2 <- r
  r2$par[1, 3] <- NA
  r2$par[2, 3] <- r$tree$Nnode + 5L
  expect_warning(pm <- spec.probmat(r2), "2 sample")
  r3 <- r
  r3$par <- r$par[-c(1, 2), , drop = FALSE]
  expect_identical(unclass(pm), unclass(spec.probmat(r3)))
  expect_warning(spec.probmat(r), NA)
})

test_that("bgmyc.spec warns with dropped count", {
  data(east10)
  r <- suppressMessages(
    bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10))
  r2 <- r
  r2$par[1, 3] <- NA
  r2$par[2, 3] <- r$tree$Nnode + 5L
  expect_warning(bgmyc.spec(r2), "2 sample")
})

test_that("bgmyc.partitions errors clearly on invalid thresholds", {
  data(east10)
  r <- suppressMessages(
    bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10))
  r2 <- r
  r2$par[1, 3] <- NA
  expect_error(bgmyc.partitions(r2), "valid integer thresholds")
  r4 <- r
  r4$par[1, 3] <- 3.5
  expect_error(bgmyc.partitions(r4), "valid integer thresholds")
})

test_that("non-integer threshold is dropped with a warning in probmat", {
  data(east10)
  r <- suppressMessages(
    bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10))
  r4 <- r
  r4$par[1, 3] <- 3.5
  expect_warning(spec.probmat(r4), "1 sample")
})
