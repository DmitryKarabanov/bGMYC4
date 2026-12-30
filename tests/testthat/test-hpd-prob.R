test_that("hpd_discrete rejects prob outside (0, 1]", {
  x <- c(1, 2, 2, 3, 3, 3, 4, 4, 5)
  for (p in c(1.5, 95, 0, -0.5))
    expect_error(hpd_discrete(x, prob = p), "must be in")
})

test_that("hpd_discrete valid coverage unchanged; prob = 1 gives full range", {
  x <- c(1, 2, 2, 3, 3, 3, 4, 4, 5)
  h <- hpd_discrete(x, 0.95)
  expect_length(h, 2L)
  expect_true(h[1] <= h[2])
  expect_identical(hpd_discrete(x, 1), c(1L, 5L))
})
