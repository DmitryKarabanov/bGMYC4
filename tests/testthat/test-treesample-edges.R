test_that("treesample flags negative internal branches invisible to is.ultrametric (1.6)", {
  tr <- structure(list(edge = matrix(c(5L,6L, 6L,1L, 6L,2L, 5L,7L, 7L,3L, 7L,4L),
                                     ncol = 2L, byrow = TRUE),
                       edge.length = c(-0.5, 3.5, 3.5, 1, 2, 2),
                       Nnode = 3L, tip.label = c("A","B","C","D")), class = "phylo")
  tr <- ape::reorder.phylo(tr, "cladewise")
  expect_true(ape::is.ultrametric(tr))          # глубины телескопируются
  z <- suppressWarnings(bgmyc.treesample(list(tr, tr), thresholds = c(1, 2)))
  expect_true(!is.null(z$edges))
  expect_true(all(z$edges$summary$n_negative == 1L))
  expect_equal(min(z$edges$summary$min_negative, na.rm = TRUE), -0.5)
  expect_true(all(z$edges$summary$n_inversions >= 1L))
})

test_that("treesample reports zero negative branches on clean trees", {
  data(east10, package = "bGMYC4")
  z <- suppressWarnings(bgmyc.treesample(east10[1:3]))
  expect_true(all(z$edges$summary$n_negative == 0L))
  expect_true(all(z$edges$summary$n_inversions == 0L))
  expect_equal(z$edges$nested$n_thresholds, 0L)
})
