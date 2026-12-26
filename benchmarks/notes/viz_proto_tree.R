# Prototype: vector tree + heatmap side by side
# Run: devtools::load_all(); source("benchmarks/notes/viz_proto_tree.R")

library(plotly)

data(east10)
tr <- east10[[1]]
ntip <- length(tr$tip.label)
cat("Tips:", ntip, "| Nodes:", tr$Nnode, "\n")

# --- Tree layout ---
fake_pp <- .discretize_pp(seq(0, 1, length.out = tr$Nnode), bins = 20L)
lay <- .tree_layout(tr, node_posterior = fake_pp)

# --- Heatmap: run a very short MCMC for a real probmat ---
cat("Running short MCMC (100 iterations)...\n")
res <- bgmyc.singlephy(tr, mcmc = 100, burnin = 10, thinning = 10)
probmat <- spec.probmat(res)

# Order tips the same way as tree layout
tree <- ape::reorder.phylo(tr, order = "cladewise")
tip_order <- tree$edge[tree$edge[, 2] <= ntip, 2]
tiplab <- tree$tip.label[tip_order]
orderedmat <- probmat[tiplab, tiplab]

# --- Normalize tree Y to match heatmap indices [1, ntip] ---
# Tree Y is currently [1, ntip] from .tree_layout, so no extra scaling needed
# But X needs normalization for display
max_x <- max(c(lay$segments$x, lay$segments$xend, lay$tips$x, lay$nodes$x))
lay$segments$x <- lay$segments$x / max_x
lay$segments$xend <- lay$segments$xend / max_x
lay$tips$x <- lay$tips$x / max_x
lay$nodes$x <- lay$nodes$x / max_x

cat("Tree Y range:", range(c(lay$segments$y, lay$segments$yend)), "\n")
cat("Heatmap dim:", dim(orderedmat), "\n")
cat("Tip order match:", identical(lay$tips$label, rownames(orderedmat)), "\n")

# --- Build plot ---
tree_width <- 0.25

p <- plot_ly(width = 1200, height = 900)

# Heatmap (right side, categorical axes with tip labels)
p <- add_heatmap(
  p,
  x = colnames(orderedmat), y = rownames(orderedmat), z = orderedmat,
  colorscale = "Greens", showscale = TRUE, zmin = 0, zmax = 1,
  xaxis = "x", yaxis = "y",
  hovertemplate = "%{y} vs %{x}<br>p = %{z:.3f}<extra></extra>"
)

# Tree edges (left side, numeric axes)
unique_colors <- unique(lay$segments$edge_color)
for (col in unique_colors) {
  idx <- which(lay$segments$edge_color == col)
  seg_x <- c(rbind(lay$segments$x[idx], lay$segments$xend[idx], NA))
  seg_y <- c(rbind(lay$segments$y[idx], lay$segments$yend[idx], NA))
  p <- add_trace(
    p,
    type = "scatter", mode = "lines",
    x = seg_x, y = seg_y,
    line = list(width = 4, color = col),
    hoverinfo = "none", showlegend = FALSE,
    xaxis = "x2", yaxis = "y2"
  )
}

# Tree nodes (with hover text)
node_colors <- vapply(lay$nodes$posterior, .get_pp_color, character(1))
node_hover <- paste0(
  "Node: ", ifelse(is.na(lay$nodes$label), "unnamed", lay$nodes$label),
  "<br>Posterior: ", ifelse(is.na(lay$nodes$posterior), "NA",
                            format(round(lay$nodes$posterior, 3), nsmall = 3))
)
p <- add_trace(
  p,
  type = "scatter", mode = "markers",
  x = lay$nodes$x, y = lay$nodes$y,
  marker = list(size = 6, color = node_colors),
  text = node_hover, hoverinfo = "text", showlegend = FALSE,
  xaxis = "x2", yaxis = "y2"
)

# Tree tips
p <- add_trace(
  p,
  type = "scatter", mode = "markers",
  x = lay$tips$x, y = lay$tips$y,
  marker = list(size = 2, color = "#000000"),
  text = lay$tips$label, hoverinfo = "text", showlegend = FALSE,
  xaxis = "x2", yaxis = "y2"
)

# --- Layout: two panels ---
p <- layout(
  p,
  # Heatmap axes (right panel)
  xaxis = list(
    title = "", showticklabels = FALSE, zeroline = FALSE,
    domain = c(tree_width, 1), side = "top"
  ),
  yaxis = list(
    title = "", showticklabels = FALSE, zeroline = FALSE,
    autorange = "reversed"
  ),
  # Tree axes (left panel)
  xaxis2 = list(
    title = "", showticklabels = FALSE, zeroline = FALSE,
    showgrid = FALSE, domain = c(0, tree_width),
    range = c(-0.05, 1.05)
  ),
  yaxis2 = list(
    title = "", showticklabels = FALSE, zeroline = FALSE,
    showgrid = FALSE, anchor = "x2",
    range = c(ntip + 0.5, 0.5)  # reversed to match heatmap
  ),
  margin = list(l = 0, r = 20, t = 40, b = 10),
  title = list(text = "Tree + Heatmap prototype", font = list(size = 14)),
  showlegend = FALSE
)

p