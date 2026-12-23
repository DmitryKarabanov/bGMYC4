#' Internal tree layout for vector rendering (plotly)
#'
#' Computes node and edge coordinates in the style of `ape::plot.phylo`
#' (cladewise, direction = "rightwards"). Negative edge lengths are clamped
#' to zero for coordinates only; the original tree object is not modified.
#'
#' @param tree An object of class `"phylo"`.
#' @param node_posterior Optional named numeric vector (names = `node.label`,
#'   values between 0 and 1) for edge colouring.
#' @param color_bins Number of colour bins used for edge colours.
#' @return A list with elements `segments`, `tips`, `nodes`.
#' @keywords internal
#' @noRd
.tree_layout <- function(tree, node_posterior = NULL, color_bins = 20L) {
  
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
  
  # Vertical segment: from (x_parent, y_parent) to (x_parent, y_child)
  # Horizontal segment: from (x_parent, y_child) to (x_child, y_child)
  segments <- data.frame(
    x    = c(px, px),
    y    = c(py, cy),
    xend = c(px, cx),
    yend = c(cy, cy),
    stringsAsFactors = FALSE
  )
  
  # True posterior values; discretisation affects colour only
  vals <- if (!is.null(node_posterior))
    .map_node_posterior(tree, node_posterior, nnode) else rep(NA_real_, nnode)
  vals_bin <- .discretize_pp(vals, color_bins)
  
  segments$edge_color <- rep("#000000", nrow(segments))
  if (!is.null(node_posterior)) {
    ec <- vapply(vals_bin, .get_pp_color, character(1))
    segments$edge_color <- rep(ec, times = 2)
  }
  
  tips <- data.frame(
    label = tree$tip.label[tip_order],
    x = x[tip_order],
    y = y[tip_order],
    stringsAsFactors = FALSE
  )
  
  # Descendant counts and node ages for hover
  desc <- .tip_descendants(tree)
  n_desc <- vapply(desc, length, integer(1))
  max_depth <- max(x[seq_len(ntip)])
  node_height <- max_depth - x[(ntip + 1):n]
  
  nodes <- data.frame(
    node_id = (ntip + 1):n,
    label = if (!is.null(tree$node.label)) tree$node.label else rep(NA_character_, nnode),
    x = x[(ntip + 1):n],
    y = y[(ntip + 1):n],
    posterior = vals,
    pp_bin = vals_bin,
    height = node_height,
    n_desc = n_desc,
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
#' Converts the output of `.tree_layout()` into a list of plotly traces
#' (segments for edges, markers for nodes and tips). These traces can be
#' added to a plotly object with `plotly::add_trace()` or used in a subplot.
#'
#' @param lay Output of `.tree_layout()`.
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
    vapply(lay$nodes$pp_bin, .get_pp_color, character(1))
  }
  
  has_label <- !is.na(lay$nodes$label) & nzchar(lay$nodes$label)
  node_name <- ifelse(has_label, lay$nodes$label, paste0("#", lay$nodes$node_id))
  node_hover <- paste0(
    "Node ", node_name,
    "<br>Descendants: ", lay$nodes$n_desc, " tips",
    "<br>Height: ", format(round(lay$nodes$height, 4)),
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

#' Discretize posterior probabilities into bins
#'
#' Rounds posterior values to bin centres. The default 20 bins (5% each)
#' reduce the number of unique colours and plotly traces.
#'
#' @param pp Numeric vector of posterior probabilities between 0 and 1.
#' @param bins Integer; number of bins. Default 20.
#' @return Numeric vector of discretized values.
#' @keywords internal
#' @noRd
.discretize_pp <- function(pp, bins = 20L) {
  pp <- pmax(0, pmin(1, pp))
  bin_idx <- floor(pp * bins)
  bin_idx <- pmin(bin_idx, bins - 1L)
  (bin_idx + 0.5) / bins
}
