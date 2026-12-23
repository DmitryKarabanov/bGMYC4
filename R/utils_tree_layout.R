#' Internal tree layout for vector rendering (plotly)
#'
#' Computes node and edge coordinates in the style of `ape::plot.phylo`
#' (cladewise, direction = "rightwards"). Negative edge lengths are clamped
#' to zero for coordinates only; the original tree object is not modified.
#'
#' @param tree An object of class `"phylo"`.
#' @param node_posterior Optional named numeric vector
#'   (names = `node.label`, values in [0, 1]) for edge colouring.
#' @return A list with elements `segments`, `tips`, `nodes`.
#' @keywords internal
#' @noRd
.tree_layout <- function(tree, node_posterior = NULL) {
  
  tree <- ape::reorder.phylo(tree, "cladewise")
  ntip <- length(tree$tip.label)
  nnode <- tree$Nnode
  n <- ntip + nnode
  
  # X-coordinates: height from root (clamp negative edges)
  tree_clamped <- tree
  tree_clamped$edge.length <- pmax(0, tree$edge.length)
  x <- ape::node.depth.edgelength(tree_clamped)
  
  # Y-coordinates: tips get sequential integers in cladewise order,
  # internal nodes get the mean of their children
  y <- numeric(n)
  tip_order <- tree$edge[tree$edge[, 2] <= ntip, 2]
  y[tip_order] <- seq_len(ntip)
  
  edge <- tree$edge
  for (i in rev(seq_len(nrow(edge)))) {
    parent <- edge[i, 1]
    child  <- edge[i, 2]
    if (parent > ntip) {
      if (y[parent] == 0) y[parent] <- y[child]
      else y[parent] <- (y[parent] + y[child]) / 2
    }
  }
  
  # Segments: two line segments per edge (vertical + horizontal)
  px <- x[edge[, 1]]
  cx <- x[edge[, 2]]
  py <- y[edge[, 1]]
  cy <- y[edge[, 2]]
  
  segments <- data.frame(
    x    = c(px, cx),
    y    = c(py, py),
    xend = c(px, cx),
    yend = c(cy, cy),
    stringsAsFactors = FALSE
  )
  
  # Edge colouring
  segments$edge_color <- rep("#000000", nrow(segments))
  if (!is.null(node_posterior)) {
    vals <- .map_node_posterior(tree, node_posterior, nnode)
    ec <- vapply(vals, .get_pp_color, character(1))
    segments$edge_color <- rep(ec, times = 2)
  }
  
  tips <- data.frame(
    label = tree$tip.label[tip_order],
    x = x[tip_order],
    y = y[tip_order],
    stringsAsFactors = FALSE
  )
  
  nodes <- data.frame(
    label = if (!is.null(tree$node.label)) tree$node.label else rep(NA_character_, nnode),
    x = x[(ntip + 1):n],
    y = y[(ntip + 1):n],
    posterior = if (!is.null(node_posterior)) .map_node_posterior(tree, node_posterior, nnode) else rep(NA_real_, nnode),
    stringsAsFactors = FALSE
  )
  
  list(segments = segments, tips = tips, nodes = nodes)
}

#' Map a named vector to internal nodes
#' @keywords internal
#' @noRd
.map_node_posterior <- function(tree, node_posterior, nnode) {
  out <- rep(NA_real_, nnode)
  if (length(node_posterior) == 0) return(out)
  
  if (!is.null(names(node_posterior)) && !is.null(tree$node.label) && length(tree$node.label) > 0) {
    idx <- match(tree$node.label, names(node_posterior))
    hit <- !is.na(idx)
    out[hit] <- unname(node_posterior[idx[hit]])
  } else if (length(node_posterior) == nnode) {
    out <- unname(node_posterior)
  } else {
    warning("Length of `node_posterior` does not match the number of internal nodes; using NA.")
  }
  out
}

#' Colour by posterior probability (red -> green)
#' @keywords internal
#' @noRd
.get_pp_color <- function(pp) {
  if (is.na(pp)) return("#CCCCCC")
  pp <- max(0, min(1, pp))
  r <- round(255 * (1 - pp))
  g <- round(179 * pp)
  sprintf("#%02X%02X%02X", r, g, 0)
}

#' Build plotly traces for a vector tree
#'
#' Converts the output of [.tree_layout()] into a list of plotly traces
#' (segments for edges, markers for nodes and tips). These traces can be
#' added to a plotly object with [plotly::add_trace()] or used in a subplot.
#'
#' @param lay Output of [.tree_layout()].
#' @param show_tip_labels Logical; if TRUE, tip labels are drawn as
#'   annotations. Default FALSE (labels clutter the view; use hover instead).
#' @param marker_size Numeric; size of node/tip markers. Default 3.
#' @param edge_width Numeric; width of edge segments. Default 1.
#' @param hoverinfo Character; hoverinfo mode for traces. Default "text".
#' @return A named list of plotly trace objects.
#' @keywords internal
#' @noRd
.tree_traces <- function(lay, show_tip_labels = FALSE, marker_size = 3,
                         edge_width = 1, hoverinfo = "text") {
  
  # Edge segments
  seg_trace <- list(
    type = "scatter",
    mode = "lines",
    x = c(rbind(lay$segments$x, lay$segments$xend, NA)),
    y = c(rbind(lay$segments$y, lay$segments$yend, NA)),
    line = list(width = edge_width, color = lay$segments$edge_color),
    hoverinfo = "none",
    name = "edges",
    showlegend = FALSE
  )
  
  # Internal node markers (coloured by posterior if available)
  node_colors <- if (all(is.na(lay$nodes$posterior))) {
    rep("#CCCCCC", nrow(lay$nodes))
  } else {
    vapply(lay$nodes$posterior, .get_pp_color, character(1))
  }
  
  node_hover <- paste0(
    "Node: ", ifelse(is.na(lay$nodes$label), "unnamed", lay$nodes$label),
    "<br>Posterior: ", ifelse(is.na(lay$nodes$posterior), "NA",
                              format(round(lay$nodes$posterior, 3), nsmall = 3))
  )
  
  node_trace <- list(
    type = "scatter",
    mode = "markers",
    x = lay$nodes$x,
    y = lay$nodes$y,
    marker = list(size = marker_size, color = node_colors),
    text = node_hover,
    hoverinfo = hoverinfo,
    name = "nodes",
    showlegend = FALSE
  )
  
  # Tip markers
  tip_trace <- list(
    type = "scatter",
    mode = "markers",
    x = lay$tips$x,
    y = lay$tips$y,
    marker = list(size = marker_size, color = "#000000"),
    text = lay$tips$label,
    hoverinfo = hoverinfo,
    name = "tips",
    showlegend = FALSE
  )
  
  list(edges = seg_trace, nodes = node_trace, tips = tip_trace)
}