test_that("prior_check: absolute/relative widths comparable across priors", {
  set.seed(1)
  post <- runif(2000, 0.2, 1.3)
  a <- bGMYC4:::.prior_check(post, 0, 1.5)
  b <- bGMYC4:::.prior_check(post, 0, 3.0)
  expect_equal(a$post_width95, b$post_width95)
  expect_equal(a$rel_width95,  b$rel_width95)
  expect_false(isTRUE(all.equal(a$contraction, b$contraction)))
  expect_equal(a$rel_width95, a$post_width95 / mean(post))
})

test_that("prior_check: legacy fields match the pre-2.2 formula", {
  set.seed(2)
  post <- runif(1500, 0, 2); lo <- 0; hi <- 2
  z <- bGMYC4:::.prior_check(post, lo, hi)
  pw <- 0.95 * (hi - lo)
  qw <- diff(unname(quantile(post, c(0.025, 0.975))))
  edge <- mean(post > hi - 0.025*(hi-lo) | post < lo + 0.025*(hi-lo))
  expect_equal(z$contraction, unname(round(1 - qw/pw, 3)))
  expect_equal(z$edge_mass, round(edge, 3))
  expect_equal(z$informative, unname((1 - qw/pw) > 0.2))
})

test_that("prior_check: zero-width prior guarded (no NaN)", {
  z <- bGMYC4:::.prior_check(rep(2, 50), 2, 2)
  expect_true(is.na(z$contraction))
  expect_true(is.na(z$informative))
  expect_equal(z$post_width95, 0)
  expect_equal(z$rel_width95, 0)
})

test_that("prior_check: integer HPD width for threshold", {
  th <- rep(13:33, each = 10)
  z  <- bGMYC4:::.prior_check(th, 2, 600, hpd = c(13L, 33L))
  expect_identical(z$post_hpd_width, 21L)
  z2 <- bGMYC4:::.prior_check(th, 2, 600)
  expect_true(is.na(z2$post_hpd_width))
})

test_that("summary.singlebgmyc exposes new prior_check fields", {
  data(east10, package = "bGMYC4")
  set.seed(123)
  r <- suppressMessages(bgmyc.singlephy(east10[[1]], mcmc = 300, burnin = 50, thinning = 10))
  s <- summary(r)
  expect_true(all(c("prior_width95","post_width95","rel_width95") %in% names(s$prior_check$py)))
  expect_true(is.na(s$prior_check$py$post_hpd_width))
  expect_type(s$prior_check$th$post_hpd_width, "integer")
})

test_that("summary.multibgmyc exposes pooled prior_check with caveat", {
  data(east10, package = "bGMYC4")
  set.seed(123)
  r <- suppressMessages(bgmyc.multiphylo(east10[1:2], mcmc = 300, burnin = 50,
                                         thinning = 10, cores = 1, seed = 123))
  s <- summary(r)
  expect_true(!is.null(s$prior_check))
  expect_true(grepl("mixture", s$prior_check_note))
})
