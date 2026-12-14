test_that("summary.singlebgmyc ESS is Geyer bulk (matches posterior)", {
  skip_if_not_installed("posterior")
  set.seed(1)
  par <- cbind(runif(100, 0, 2), runif(100, 0, 2),
               sample(2:50, 100, TRUE), runif(100, 100, 200))
  fake <- structure(list(par = par, accept = c(0.3, 0.3, 0.3),
                         tree = NULL, mrca = NULL, priors = NULL),
                    class = "singlebgmyc")
  s <- summary(fake)
  expect_length(s$ESS, 4)
  expect_equal(s$ESS, apply(par, 2, posterior::ess_bulk), tolerance = 1e-8)
})
