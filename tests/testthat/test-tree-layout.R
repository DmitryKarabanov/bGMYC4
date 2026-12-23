test_that(".tree_layout returns correct structure", {
  data(east10)
  tr <- east10[[1]]
  
  lay <- .tree_layout(tr)
  
  expect_type(lay, "list")
  expect_named(lay, c("segments", "tips", "nodes"))
  
  expect_s3_class(lay$segments, "data.frame")
  expect_true(all(c("x", "y", "xend", "yend", "edge_color") %in% names(lay$segments)))
  
  expect_s3_class(lay$tips, "data.frame")
  expect_equal(nrow(lay$tips), length(tr$tip.label))
  expect_equal(sort(lay$tips$label), sort(tr$tip.label))
  
  expect_s3_class(lay$nodes, "data.frame")
  expect_equal(nrow(lay$nodes), tr$Nnode)
})

test_that(".tree_layout y-coordinates match ape::plot.phylo tip ordering", {
  skip_if_not_installed("ape")
  data(east10)
  tr <- east10[[1]]
  ntip <- length(tr$tip.label)
  
  # Get coordinates from ape via temporary device
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp, width = 100, height = 100)
  ape::plot.phylo(tr, show.tip.label = FALSE, no.margin = TRUE)
  lp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  grDevices::dev.off()
  unlink(tmp)
  
  lay <- .tree_layout(tr)
  
  # Tips are indices 1..ntip in ape's coordinate vectors
  ape_tip_y <- lp$yy[seq_len(ntip)]
  ape_order <- order(ape_tip_y)
  
  # Our tips sorted by y
  our_order <- order(lay$tips$y)
  
  # Labels in ascending-y order must match
  expect_equal(lay$tips$label[our_order], tr$tip.label[ape_order])
})

test_that(".tree_layout clamps negative edges", {
  skip_if_not_installed("ape")
  tr <- ape::rtree(5)
  tr$edge.length[2] <- -0.5
  
  lay <- .tree_layout(tr)
  
  expect_true(all(lay$segments$x >= 0))
  expect_true(all(lay$segments$xend >= 0))
  expect_true(all(lay$tips$x >= 0))
  expect_true(all(lay$nodes$x >= 0))
})

test_that(".map_node_posterior handles named and positional modes", {
  data(east10)
  tr <- east10[[1]]
  nnode <- tr$Nnode
  
  # Positional mode
  vals_pos <- seq(0, 1, length.out = nnode)
  lay_pos <- .tree_layout(tr, node_posterior = vals_pos)
  expect_false(any(is.na(lay_pos$nodes$posterior)))
  expect_equal(lay_pos$nodes$posterior, vals_pos)
  
  # Named mode (if node.label exists)
  if (!is.null(tr$node.label) && length(tr$node.label) > 0) {
    named_vals <- stats::setNames(runif(length(tr$node.label)), tr$node.label)
    lay_named <- .tree_layout(tr, node_posterior = named_vals)
    expect_false(any(is.na(lay_named$nodes$posterior)))
  }
  
  # Length mismatch should warn
  expect_warning(
    .tree_layout(tr, node_posterior = c(0.5, 0.5)),
    "does not match"
  )
})

test_that(".get_pp_color returns valid HEX", {
  expect_equal(.get_pp_color(NA), "#CCCCCC")
  expect_equal(.get_pp_color(0), "#FF0000")
  expect_equal(.get_pp_color(1), "#00B300")
  expect_match(.get_pp_color(0.5), "^#[0-9A-F]{6}$")
})

test_that(".tree_traces returns three traces with correct types", {
  data(east10)
  tr <- east10[[1]]
  lay <- .tree_layout(tr)
  traces <- .tree_traces(lay)
  
  expect_type(traces, "list")
  expect_named(traces, c("edges", "nodes", "tips"))
  
  expect_equal(traces$edges$type, "scatter")
  expect_equal(traces$edges$mode, "lines")
  
  expect_equal(traces$nodes$type, "scatter")
  expect_equal(traces$nodes$mode, "markers")
  
  expect_equal(traces$tips$type, "scatter")
  expect_equal(traces$tips$mode, "markers")
})

test_that(".tree_traces edge segments use NA separators", {
  data(east10)
  tr <- east10[[1]]
  lay <- .tree_layout(tr)
  traces <- .tree_traces(lay)
  
  # x vector should contain NA separators between segments
  expect_true(any(is.na(traces$edges$x)))
})

test_that(".tree_traces hover text includes node info", {
  data(east10)
  tr <- east10[[1]]
  nnode <- tr$Nnode
  vals <- seq(0, 1, length.out = nnode)
  lay <- .tree_layout(tr, node_posterior = vals)
  traces <- .tree_traces(lay)
  
  expect_true(all(grepl("Node", traces$nodes$text)))
  expect_true(all(grepl("Descendants:", traces$nodes$text)))
  expect_true(all(grepl("Posterior:", traces$nodes$text)))
})
