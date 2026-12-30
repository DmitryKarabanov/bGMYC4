# Bosmina MCC-601: square tree panel + square heatmap, k-chart and slider fitted beneath
# LOCAL ONLY - private data, do not commit
# Run: devtools::load_all(); source("C:/GEN/bosmina_data/viz_bosmina_proto6.R")

library(plotly)

# === 1. Data ===
mc   <- readRDS("benchmarks/bosmina/mcc_comparison.rds")
res  <- mc$full$pooled
tree <- res$tree
pm   <- mc$full$pm
ntip <- length(tree$tip.label)

p <- bgmyc.partitions(res)
m <- bgmyc.median(p)
b <- bgmyc.ball(p, m)

pp_real <- readRDS("benchmarks/bosmina/local_beast_pp_601.rds")
stopifnot(length(pp_real) == tree$Nnode,
          abs(sum(p$weights) - 1) < 1e-12,
          m$vi[m$row] == 0)

# === 2. Tree layout with real BEAST2 posteriors ===
lay <- .tree_layout(tree, node_posterior = pp_real, color_bins = 20L)
max_x <- max(c(lay$segments$x, lay$segments$xend))
lay$segments$x    <- lay$segments$x    / max_x
lay$segments$xend <- lay$segments$xend / max_x
lay$tips$x        <- lay$tips$x        / max_x
lay$nodes$x       <- lay$nodes$x       / max_x

plot_labels <- lay$tips$label
orderedmat  <- pm[plot_labels, plot_labels]
colmap      <- match(plot_labels, p$tips)
stopifnot(identical(plot_labels, rownames(orderedmat)),
          nrow(orderedmat) == ncol(orderedmat))

k   <- apply(p$partitions, 1L, max)
ord <- order(k, -p$weights)

# === 3. Pixel geometry: two equal squares, chart and slider under them ===
panel_px  <- 660      # side of each square panel (single knob for overall scale)
gap_px    <- 26       # horizontal gap between tree and heatmap
chart_px  <- 210      # plotting height of the k-chart
gapmid_px <- 58       # breathing room for the legend line
axis_px   <- 44       # x ticks + axis title
slider_px <- 48       # slider track zone
mar_l <- 72; mar_r <- 84; mar_t <- 76; mar_b <- 34

PW <- panel_px + gap_px + panel_px
PH <- panel_px + gapmid_px + chart_px + axis_px + slider_px
W  <- PW + mar_l + mar_r
H  <- PH + mar_t + mar_b

tree_x  <- c(0, panel_px / PW)
map_x   <- c((panel_px + gap_px) / PW, 1)
top_y   <- c((slider_px + axis_px + chart_px + gapmid_px) / PH, 1)
chart_y <- c((slider_px + axis_px) / PH, (slider_px + axis_px + chart_px) / PH)
slider_y  <- slider_px / PH
legend_y  <- (slider_px + axis_px + chart_px + gapmid_px * 0.5) / PH
cb_len    <- panel_px / PH
cb_y      <- (top_y[1] + 1) / 2

cat(sprintf("Geometry: tree %dx%d px, heatmap %dx%d px (1:1), field %dx%d px\n",
            round((tree_x[2] - tree_x[1]) * PW), round((top_y[2] - top_y[1]) * PH),
            round((map_x[2] - map_x[1]) * PW),  round((top_y[2] - top_y[1]) * PH),
            W, H))

# === 4. Palette ===
COL_IN   <- "#238B45"; COL_OUT <- "#AEB6BD"
COL_MED  <- "#B2182B"; COL_CUR <- "#2166AC"
TRK_BG   <- "#F1F7F2"; TRK_BR <- "#A1D99B"; TRK_ACT <- "#74C476"

green_pal <- list(
  c(0.00, "#F7FCF5"), c(0.15, "#E5F5E0"), c(0.30, "#C7E9C0"),
  c(0.45, "#A1D99B"), c(0.60, "#74C476"), c(0.75, "#41AB5D"),
  c(0.90, "#238B45"), c(1.00, "#005A32"))

cluster_pal <- function(n) {
  h <- seq(15, 375, length.out = n + 1L)[seq_len(n)] %% 360
  grDevices::hcl(h = h, c = 70, l = 60)
}

kmin <- min(k); kmax <- max(k)
wmax <- max(p$weights)
xbot <- c(kmin - 1, kmax + 1)
dyw  <- wmax * 0.05

hov <- sprintf("row %d<br>k = %d<br>weight = %.4f<br>VI = %.4f nats<br>%s",
               seq_len(p$n_unique), k, p$weights, m$vi,
               ifelse(b$inside, "inside 95% ball", "outside ball"))

ann_static <- list(
  list(xref = "paper", yref = "paper", x = 0, y = legend_y, xanchor = "left",
       showarrow = FALSE, font = list(size = 12),
       text = paste0(
         "<span style='color:", COL_IN, "'>&#9679;</span> inside 95% ball",
         "&nbsp;&nbsp;<span style='color:", COL_OUT, "'>&#9679;</span> outside",
         "&nbsp;&nbsp;&#9679; posterior weight",
         "&nbsp;&nbsp;<span style='color:", COL_MED, "'>&#9679;</span> VI median",
         "&nbsp;&nbsp;<span style='color:", COL_CUR, "'>&#9474;</span> current partition",
         sprintf("&nbsp;&nbsp;&nbsp;ball radius = %.4f nats", b$radius))))

# === 5. Per-step payloads (R computes, plotly.js applies) ===
steps <- vector("list", length(ord))
for (i in seq_along(ord)) {
  u   <- ord[i]
  cid <- p$partitions[u, colmap]
  r   <- rle(cid)
  stopifnot(length(r$lengths) == max(cid))            # contiguity gate
  block_id <- rep(seq_along(r$lengths), r$lengths)
  pal      <- cluster_pal(max(cid))
  colors_u <- pal[block_id]
  
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  blocks <- lapply(seq_along(r$lengths), function(j) {
    list(type = "rect", xref = "x", yref = "y",
         x0 = starts[j] - 1.5, x1 = ends[j] - 0.5,
         y0 = starts[j] - 1.5, y1 = ends[j] - 0.5,
         line = list(color = pal[j], width = 1.2),
         fillcolor = "rgba(0,0,0,0)")
  })
  
  cur <- list(
    list(type = "line", xref = "x3", yref = "y3 domain",
         x0 = k[u], x1 = k[u], y0 = 0, y1 = 1,
         line = list(color = COL_CUR, width = 2, dash = "dot")),
    list(type = "circle", xref = "x3", yref = "y3",
         x0 = k[u] - 0.75, x1 = k[u] + 0.75,
         y0 = p$weights[u] - dyw, y1 = p$weights[u] + dyw,
         line = list(color = COL_CUR, width = 2.5), fillcolor = "rgba(0,0,0,0)"))
  
  thr <- sort(unique(p$provenance$threshold[p$provenance$row == u]))
  t_str <- if (length(thr) == 1L) as.character(thr) else sprintf("%d-%d", min(thr), max(thr))
  badge <- if (b$inside[u])
    sprintf("<span style='color:%s'><b>INSIDE 95%% ball</b></span>", COL_IN) else
      "<span style='color:#7C858C'>outside ball</span>"
  
  info_u <- list(
    x = 0.5, y = 1.045, xref = "paper", yref = "paper", showarrow = FALSE,
    align = "center", font = list(size = 14),
    text = sprintf(
      "<b>t = %s &nbsp;|&nbsp; k = %d</b> &nbsp;|&nbsp; weight = %.4f &nbsp;|&nbsp; VI to median = %.4f nats &nbsp;|&nbsp; %s",
      t_str, k[u], p$weights[u], m$vi[u], badge))
  
  steps[[i]] <- list(
    method = "update", label = as.character(k[u]),
    args = list(
      list("marker.color" = list(colors_u),
           "text" = list(paste0(plot_labels, "<br>Cluster: ", cid))),
      list(shapes = c(blocks, cur),
           annotations = c(list(info_u), ann_static)),
      NULL))
}
cat("Contiguity gate passed for all", length(ord), "partitions\n")

# === 6. Figure ===
fig <- plot_ly(width = W, height = H)

fig <- add_heatmap(fig,
                   x = colnames(orderedmat), y = rownames(orderedmat), z = orderedmat,
                   colorscale = green_pal, zmin = 0, zmax = 1, showscale = TRUE,
                   colorbar = list(title = list(text = "p(same)"), len = cb_len, y = cb_y,
                                   yanchor = "middle", thickness = 14, x = 1.005, xanchor = "left"),
                   xaxis = "x", yaxis = "y",
                   hovertemplate = "%{y} vs %{x}<br>p = %{z:.3f}<extra></extra>")

uc <- unique(lay$segments$edge_color)
for (col in uc) {
  idx <- which(lay$segments$edge_color == col)
  fig <- add_trace(fig, type = "scatter", mode = "lines",
                   x = c(rbind(lay$segments$x[idx], lay$segments$xend[idx], NA)),
                   y = c(rbind(lay$segments$y[idx], lay$segments$yend[idx], NA)),
                   line = list(width = 2, color = col),
                   hoverinfo = "none", showlegend = FALSE, xaxis = "x2", yaxis = "y2")
}

fig <- add_trace(fig, type = "scatter", mode = "markers",
                 x = lay$nodes$x, y = lay$nodes$y,
                 marker = list(size = 4, color = vapply(lay$nodes$pp_bin, .get_pp_color, character(1))),
                 text = paste0("Node #", lay$nodes$node_id,
                               "<br>Descendants: ", lay$nodes$n_desc, " tips",
                               "<br>Height: ", format(round(lay$nodes$height, 4)),
                               "<br>Posterior: ", format(round(lay$nodes$posterior, 4), nsmall = 4)),
                 hoverinfo = "text", showlegend = FALSE, xaxis = "x2", yaxis = "y2")

tip_idx0 <- 1L + length(uc) + 1L
i_med <- which(ord == m$row)
med   <- steps[[i_med]]

fig <- add_trace(fig, type = "scatter", mode = "markers",
                 x = lay$tips$x, y = lay$tips$y,
                 marker = list(size = 3, color = med$args[[1]][["marker.color"]][[1]]),
                 text = med$args[[1]][["text"]][[1]],
                 hoverinfo = "text", showlegend = FALSE, xaxis = "x2", yaxis = "y2")

for (i in seq_along(steps)) steps[[i]]$args[[3]] <- tip_idx0

# --- bottom chart: posterior weight along k, full field width ---
for (grp in list(list(sel = !b$inside, col = COL_OUT),
                 list(sel =  b$inside, col = COL_IN))) {
  s <- grp$sel
  fig <- add_trace(fig, type = "scatter", mode = "lines",
                   x = c(rbind(k[s], k[s], NA)),
                   y = c(rbind(rep(0, sum(s)), p$weights[s], NA)),
                   line = list(width = 2, color = grp$col), opacity = 0.5,
                   hoverinfo = "none", showlegend = FALSE, xaxis = "x3", yaxis = "y3")
  fig <- add_trace(fig, type = "scatter", mode = "markers",
                   x = k[s], y = p$weights[s], text = hov[s], hoverinfo = "text",
                   marker = list(size = 9, symbol = "circle", color = grp$col,
                                 line = list(width = 0.8, color = "#FFFFFF")),
                   showlegend = FALSE, xaxis = "x3", yaxis = "y3")
}
fig <- add_trace(fig, type = "scatter", mode = "markers",
                 x = m$n_clusters, y = m$probability,
                 marker = list(size = 16, symbol = "circle", color = COL_MED,
                               line = list(width = 1.2, color = "#FFFFFF")),
                 text = sprintf("VI median<br>k = %d<br>weight = %.4f", m$n_clusters, m$probability),
                 hoverinfo = "text", showlegend = FALSE, xaxis = "x3", yaxis = "y3")

# === 7. Layout ===
fig <- layout(fig,
              xaxis  = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                            domain = map_x, side = "top",
                            range = c(-0.5, ntip - 0.5), constrain = "domain"),
              yaxis  = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                            domain = top_y, range = c(ntip - 0.5, -0.5),
                            scaleanchor = "x", scaleratio = 1, constrain = "domain"),
              xaxis2 = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                            showgrid = FALSE, domain = tree_x, range = c(-0.05, 1.05)),
              yaxis2 = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                            showgrid = FALSE, anchor = "x2", domain = top_y,
                            range = c(ntip + 0.5, 0.5)),
              xaxis3 = list(title = list(text = "Number of lineages (k)",
                                         font = list(size = 13), standoff = 6),
                            anchor = "y3", side = "bottom", domain = c(0, 1),
                            range = xbot, zeroline = FALSE, gridcolor = "#EDEFF2",
                            tickfont = list(size = 11), ticklen = 3),
              yaxis3 = list(title = list(text = "Posterior weight", font = list(size = 12)),
                            anchor = "x3", side = "left", domain = chart_y,
                            range = c(0, wmax * 1.18), gridcolor = "#EDEFF2",
                            zeroline = FALSE, tickfont = list(size = 10)),
              margin = list(l = mar_l, r = mar_r, t = mar_t, b = mar_b),
              showlegend = FALSE,
              plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF",
              shapes = med$args[[2]]$shapes,
              annotations = med$args[[2]]$annotations,
              sliders = list(list(
                active = i_med - 1L,
                x = 0, len = 1, y = slider_y,
                pad = list(t = 0, b = 0),
                bgcolor = TRK_BG, bordercolor = TRK_BR, borderwidth = 1,
                activebgcolor = TRK_ACT, tickcolor = TRK_BR, ticklen = 0,
                font = list(size = 10, color = "#3F4A44"),
                currentvalue = list(prefix = "k = ", font = list(size = 15, color = "#1B3B24")),
                transition = list(duration = 0),
                steps = steps)))

fig