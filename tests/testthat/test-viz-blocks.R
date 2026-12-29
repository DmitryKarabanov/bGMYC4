test_that("block outlines follow cluster colours; one rectangle per run", {
  blk <- bGMYC4:::.viz_blocks(c(1L, 1L, 2L, 2L))
  pal <- bGMYC4:::.viz_cluster_pal(2L)
  expect_length(blk$shapes, 2L)
  expect_identical(blk$shapes[[1]]$line$color, pal[1])
  expect_identical(blk$shapes[[2]]$line$color, pal[2])
  expect_true(blk$contiguous)
})

test_that("a split cluster gives several rectangles and contiguous = FALSE", {
  blk <- bGMYC4:::.viz_blocks(c(1L, 2L, 1L))
  expect_length(blk$shapes, 3L)
  expect_false(blk$contiguous)
  expect_identical(blk$shapes[[1]]$line$color, blk$shapes[[3]]$line$color)
})
