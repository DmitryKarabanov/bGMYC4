# Bosmina prototype: real tree + real probmat from snapshot
# LOCAL ONLY
# Run: devtools::load_all(); source("C:/GEN/bosmina_data/viz_bosmina_proto2.R")

library(plotly)

# === 1. Load snapshot ===
mc <- readRDS("benchmarks/bosmina/mcc_comparison.rds")
tree <- mc$full$pooled$tree
pm <- mc$full$pm
ntip <- length(tree$tip.label)
cat("Tips:", ntip, "| Nodes:", tree$Nnode, "| probmat dim:", dim(pm), "\n")

# === 2. Synthetic node_posterior for testing (no BEAST2 annotations in snapshot) ===
set.seed(42)
fake_pp <- runif(tree$Nnode, 0.5, 1.0)   # typical BEAST2 posterior range
pp_disc <- .discretize_pp(fake_pp, bins = 20L)

# === 3. Tree layout ===
lay <- .tree_layout(tree, node_posterior = pp_disc)

# Normalize X for display
max_x <- max(c(lay$segments$x, lay$segments$xend, lay$tips$x, lay$nodes$x))
lay$segments$x    <- lay$segments$x    / max_x
lay$segments$xend <- lay$segments$xend / max_x
lay$tips$x        <- lay$tips$x        / max_x
lay$nodes$x       <- lay$nodes$x       / max_x

# === 4. Order probmat to match tree cladewise order ===
tree_ord <- ape::reorder.phylo(tree, order = "cladewise")
tip_order_idx <- tree_ord$edge[tree_ord$edge[, 2] <= ntip, 2]
tiplab <- tree_ord$tip.label[tip_order_idx]

# Check alignment
cat("rownames(pm) match tip.label:", identical(rownames(pm), tree$tip.label), "\n")
orderedmat <- pm[tiplab, tiplab]
cat("Tip order match with layout:", identical(lay$tips$label, rownames(orderedmat)), "\n")

# === 5. Build figure ===
tree_width <- 0.25
p <- plot_ly(width = 1400, height = 1100)

# Heatmap (right) — explicit light-to-dark palette (0 = light, 1 = dark)
green_pal <- list(
  c(0.00, "#F7FCF5"), c(0.15, "#E5F5E0"), c(0.30, "#C7E9C0"),
  c(0.45, "#A1D99B"), c(0.60, "#74C476"), c(0.75, "#41AB5D"),
  c(0.90, "#238B45"), c(1.00, "#005A32")
)

p <- add_heatmap(
  p, x = colnames(orderedmat), y = rownames(orderedmat), z = orderedmat,
  colorscale = green_pal, showscale = TRUE, zmin = 0, zmax = 1,
  reversescale = FALSE,
  xaxis = "x", yaxis = "y",
  hovertemplate = "%{y} vs %{x}<br>p = %{z:.3f}<extra></extra>"
)

# Tree edges grouped by colour
unique_colors <- unique(lay$segments$edge_color)
cat("Edge colour groups:", length(unique_colors), "\n")
for (col in unique_colors) {
  idx <- which(lay$segments$edge_color == col)
  seg_x <- c(rbind(lay$segments$x[idx], lay$segments$xend[idx], NA))
  seg_y <- c(rbind(lay$segments$y[idx], lay$segments$yend[idx], NA))
  p <- add_trace(p,
                 type = "scatter", mode = "lines",
                 x = seg_x, y = seg_y,
                 line = list(width = 4, color = col),
                 hoverinfo = "none", showlegend = FALSE,
                 xaxis = "x2", yaxis = "y2")
}

# Tree nodes
node_colors <- vapply(lay$nodes$posterior, .get_pp_color, character(1))
has_label <- !is.na(lay$nodes$label) & nzchar(lay$nodes$label)
node_name <- ifelse(has_label, lay$nodes$label, paste0("#", lay$nodes$node_id))
node_hover <- paste0(
  "Node ", node_name,
  "<br>Descendants: ", lay$nodes$n_desc, " tips",
  "<br>Height: ", format(round(lay$nodes$height, 4)),
  "<br>Posterior: ", ifelse(is.na(lay$nodes$posterior), "NA",
                            format(round(lay$nodes$posterior, 3), nsmall = 3)))
p <- add_trace(p,
               type = "scatter", mode = "markers",
               x = lay$nodes$x, y = lay$nodes$y,
               marker = list(size = 4, color = node_colors),
               text = node_hover, hoverinfo = "text", showlegend = FALSE,
               xaxis = "x2", yaxis = "y2")

# Tree tips
p <- add_trace(p,
               type = "scatter", mode = "markers",
               x = lay$tips$x, y = lay$tips$y,
               marker = list(size = 1.5, color = "#000000"),
               text = lay$tips$label, hoverinfo = "text", showlegend = FALSE,
               xaxis = "x2", yaxis = "y2")

# Layout
p <- layout(p,
            xaxis  = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                          domain = c(tree_width, 1), side = "top"),
            yaxis  = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                          autorange = "reversed"),
            xaxis2 = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                          showgrid = FALSE, domain = c(0, tree_width),
                          range = c(-0.05, 1.05)),
            yaxis2 = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                          showgrid = FALSE, anchor = "x2",
                          range = c(ntip + 0.5, 0.5)),
            margin = list(l = 0, r = 20, t = 40, b = 10),
            title  = list(text = "Bosmina MCC-601: tree + heatmap", font = list(size = 14)),
            showlegend = FALSE)

p