test_that(".viz_geometry makes both panels exactly square", {
  g <- .viz_geometry(panel_px = 660, show_tree = TRUE, with_chart = TRUE)
  w_map <- (g$map_x[2] - g$map_x[1]) * g$PW
  h_top <- (g$top_y[2] - g$top_y[1]) * g$PH
  w_tree <- (g$tree_x[2] - g$tree_x[1]) * g$PW
  expect_equal(w_map, h_top, tolerance = 1e-9)
  expect_equal(w_tree, h_top, tolerance = 1e-9)
  
  g0 <- .viz_geometry(panel_px = 500, show_tree = FALSE, with_chart = FALSE)
  expect_equal((g0$map_x[2] - g0$map_x[1]) * g0$PW,
               (g0$top_y[2] - g0$top_y[1]) * g0$PH, tolerance = 1e-9)
})

test_that(".viz_blocks colours follow canonical ids and report contiguity", {
  cid <- c(1L, 1L, 2L, 3L, 3L)
  b <- .viz_blocks(cid)
  expect_true(b$contiguous)
  expect_equal(length(b$shapes), 3L)
  expect_equal(b$colors[1], b$colors[2])
  expect_false(b$colors[2] == b$colors[3])
  
  split <- c(1L, 2L, 1L)
  b2 <- .viz_blocks(split)
  expect_false(b2$contiguous)
  expect_equal(length(b2$shapes), 3L)
  expect_equal(b2$colors[1], b2$colors[3])
})

test_that(".viz_palette runs light to dark", {
  pal <- .viz_palette("green")
  expect_equal(pal[[1]][[1]], 0)
  expect_equal(pal[[length(pal)]][[1]], 1)
  expect_error(.viz_palette("nope"), "Unknown palette")
})

test_that(".viz_entries aggregates by k above max_steps", {
  set.seed(123)
  data(east10)
  res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10)
  p <- bgmyc.partitions(res); m <- bgmyc.median(p); b <- bgmyc.ball(p, m)
  
  e <- .viz_entries(p, m, b, by = "partition", max_steps = 10000L)
  expect_equal(nrow(e$ent), p$n_unique)
  expect_equal(sum(e$ent$weight), 1, tolerance = 1e-12)
  expect_true(all(e$ent$vi == m$vi[e$ent$row]))
  expect_true(all(e$ent$inside == b$inside[e$ent$row]))
  
  ek <- .viz_entries(p, m, b, by = "k")
  expect_equal(sum(ek$ent$weight), 1, tolerance = 1e-12)
  expect_true(all(ek$ent$ball_share >= 0 & ek$ent$ball_share <= 1))
  expect_error(.viz_entries(p, m, b, by = "partition", max_steps = 1L),
               "max_steps")
})

test_that("plot.interactive.partitions builds a widget with a synced slider", {
  skip_if_not_installed("plotly")
  set.seed(123)
  data(east10)
  tr <- east10[[1]]
  res <- bgmyc.singlephy(tr, mcmc = 200, burnin = 20, thinning = 10)
  p <- bgmyc.partitions(res)
  m <- bgmyc.median(p)
  
  fig <- plot.interactive.partitions(p, m = m, tree = tr)
  expect_s3_class(fig, "plotly")
  
  built <- plotly::plotly_build(fig)
  sl <- built$x$layout$sliders
  if (is.null(sl)) {
    for (a in built$x$layoutAttrs) if (!is.null(a$sliders)) sl <- a$sliders
  }
  expect_false(is.null(sl))
  expect_equal(length(sl[[1]]$steps), p$n_unique)
  
  ord <- order(apply(p$partitions, 1L, max), -p$weights)
  expect_equal(sl[[1]]$active, which(ord == m$row) - 1L)
  
  # every step retargets the tip trace and carries a full colour vector
  idx <- vapply(sl[[1]]$steps, function(s) s$args[[3]], numeric(1))
  expect_true(all(idx == idx[1]))
  lens <- vapply(sl[[1]]$steps,
                 function(s) length(s$args[[1]][["marker.color"]][[1]]), numeric(1))
  expect_true(all(lens == length(tr$tip.label)))
})

test_that("plot.interactive.probmat vector and png modes build without warnings", {
  skip_if_not_installed("plotly"); skip_if_not_installed("base64enc")
  set.seed(123)
  data(east10)
  tr <- east10[[1]]
  res <- bgmyc.singlephy(tr, mcmc = 200, burnin = 20, thinning = 10)
  pm <- spec.probmat(res)
  
  expect_warning(v <- plot.interactive.probmat(pm, tr, tree_mode = "vector"), NA)
  expect_s3_class(v, "plotly")
  expect_warning(g <- plot.interactive.probmat(pm, tr), NA)
  expect_s3_class(g, "plotly")
})

test_that("reconstructed probmat matches spec.probmat", {
  set.seed(123)
  data(east10)
  res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10)
  p <- bgmyc.partitions(res)
  rec <- .partitions_probmat(p)
  ref <- spec.probmat(res)
  expect_equal(unname(unclass(rec[rownames(ref), colnames(ref)])),
               unname(unclass(ref)), tolerance = 1e-10)
})
