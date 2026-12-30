test_that("py2 > 2 warns about the degenerate mode (2.2)", {
  data(east10, package = "bGMYC4")
  expect_warning(
    suppressMessages(bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10,
                                     thinning = 10, py2 = 3)),
    "degenerate")
})
