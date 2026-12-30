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

test_that("edge colours follow the child node's posterior", {
  tr <- ape::read.tree(text = "(((a:1,b:1):1,(c:1,d:1):1):1,(e:2,f:2):1);")
  tr <- ape::reorder.phylo(tr, "cladewise")
  tr$node.label <- paste0("n", seq_len(tr$Nnode))
  pp <- setNames(seq_len(tr$Nnode) / (tr$Nnode + 1), tr$node.label)
  lay <- bGMYC4:::.tree_layout(tr, pp, color_bins = 20L)
  ntip <- length(tr$tip.label); E <- nrow(tr$edge); child <- tr$edge[, 2]
  want <- rep("#CCCCCC", E)   # terminal branches carry no clade posterior
  ii <- child > ntip
  want[ii] <- vapply(bGMYC4:::.discretize_pp(unname(pp[child[ii] - ntip]), 20L),
                     bGMYC4:::.get_pp_color, character(1))
  expect_identical(nrow(lay$segments), 2L * E)
  expect_identical(lay$segments$edge_color[seq_len(E)], want)
  expect_identical(lay$segments$edge_color[E + seq_len(E)], want)
})

test_that("node_posterior does not break on a polytomous tree", {
  tr <- ape::read.tree(text = "((a:1,b:1,c:1):1,d:2):0;")
  tr$node.label <- paste0("n", seq_len(tr$Nnode))
  pp <- setNames(rep(0.5, tr$Nnode), tr$node.label)
  lay <- bGMYC4:::.tree_layout(tr, pp)
  expect_identical(nrow(lay$segments), 2L * nrow(tr$edge))
})

test_that("edge colours follow the child node's posterior", {
  tr <- ape::rcoal(6)
  tr$node.label <- paste0("n", seq_len(tr$Nnode))
  pp <- setNames(seq_len(tr$Nnode) / (tr$Nnode + 1), tr$node.label)
  lay <- bGMYC4:::.tree_layout(tr, pp, color_bins = 20L)
  ntip <- length(tr$tip.label); E <- nrow(tr$edge); child <- tr$edge[, 2]
  want <- rep("#CCCCCC", E)                 # terminal branches: no clade posterior
  ii <- child > ntip
  want[ii] <- vapply(bGMYC4:::.discretize_pp(unname(pp[child[ii] - ntip]), 20L),
                     bGMYC4:::.get_pp_color, character(1))
  expect_identical(nrow(lay$segments), 2L * E)
  expect_identical(lay$segments$edge_color[seq_len(E)], want)
  expect_identical(lay$segments$edge_color[E + seq_len(E)], want)
})

test_that("without node_posterior all edges stay black", {
  tr <- ape::rcoal(6)
  lay <- bGMYC4:::.tree_layout(tr)
  expect_true(all(lay$segments$edge_color == "#000000"))
})

test_that("internal node y is the arithmetic mean of its children", {
  tr <- ape::read.tree(text = "((a:1,b:1,c:1):1,d:2);")   # 3-way polytomy
  tr <- ape::reorder.phylo(tr, "cladewise")
  lay <- bGMYC4:::.tree_layout(tr)
  ntip <- length(tr$tip.label)
  y <- numeric(ntip + tr$Nnode)
  y[match(lay$tips$label, tr$tip.label)] <- lay$tips$y
  y[lay$nodes$node_id] <- lay$nodes$y
  kids <- split(tr$edge[, 2], tr$edge[, 1])
  for (nd in lay$nodes$node_id) {
    expect_equal(y[nd], mean(y[kids[[as.character(nd)]]]), tolerance = 1e-12)
  }
})
