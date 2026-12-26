# Internal helpers for the interactive visual panel (vector tree + heatmap + k-chart).
# All numerical payloads are precomputed here; plotly.js only applies them.

#' Colour scale for the conspecificity heatmap (light at 0, dark at 1)
#' @noRd
.viz_palette <- function(palette = "green") {
  cols <- switch(palette,
                 green   = c("#F7FCF5", "#E5F5E0", "#C7E9C0", "#A1D99B",
                             "#74C476", "#41AB5D", "#238B45", "#005A32"),
                 viridis = c("#440154", "#31688E", "#35B779", "#FDE725"),
                 RdYlBu  = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
                 warm    = c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C",
                             "#FD8D3C", "#FC4E2A", "#E31A1C"),
                 stop("Unknown palette: ", palette))
  stops <- seq(0, 1, length.out = length(cols))
  lapply(seq_along(cols), function(i) list(stops[i], cols[i]))
}

#' Distinct colours for cluster ids
#' @noRd
.viz_cluster_pal <- function(n) {
  n <- max(1L, as.integer(n))
  h <- seq(15, 375, length.out = n + 1L)[seq_len(n)] %% 360
  grDevices::hcl(h = h, c = 70, l = 60)
}

#' Pixel geometry: two equal square panels, optional chart and slider beneath
#' @noRd
.viz_geometry <- function(panel_px = 660, gap_px = 26, show_tree = TRUE,
                          with_chart = FALSE, chart_px = 210, gapmid_px = 58,
                          axis_px = 44, slider_px = 48) {
  panel_px <- as.numeric(panel_px)
  if (!is.finite(panel_px) || panel_px < 200)
    stop("'panel_px' must be a finite number >= 200.")
  PW <- if (show_tree) panel_px + gap_px + panel_px else panel_px
  bottom_px <- if (with_chart) gapmid_px + chart_px + axis_px + slider_px else 0
  PH <- panel_px + bottom_px
  mar_l <- if (with_chart) 72 else 20
  mar_r <- 84; mar_t <- 76; mar_b <- if (with_chart) 34 else 20
  
  top_y <- c(bottom_px, PH) / PH
  list(
    W = PW + mar_l + mar_r, H = PH + mar_t + mar_b, PW = PW, PH = PH,
    tree_x = if (show_tree) c(0, panel_px / PW) else NULL,
    map_x  = if (show_tree) c((panel_px + gap_px) / PW, 1) else c(0, 1),
    top_y  = top_y,
    chart_y  = if (with_chart) c((slider_px + axis_px) / PH,
                                 (slider_px + axis_px + chart_px) / PH) else NULL,
    slider_y = if (with_chart) slider_px / PH else NULL,
    legend_y = if (with_chart)
      (slider_px + axis_px + chart_px + gapmid_px * 0.5) / PH else NULL,
    cb_len = panel_px / PH, cb_y = (top_y[1] + 1) / 2,
    margin = list(l = mar_l, r = mar_r, t = mar_t, b = mar_b))
}

#' Normalise tree x coordinates to the unit interval for display only
#' @noRd
.viz_normalise_x <- function(lay) {
  mx <- max(c(lay$segments$x, lay$segments$xend))
  if (!is.finite(mx) || mx <= 0) mx <- 1
  lay$segments$x    <- lay$segments$x    / mx
  lay$segments$xend <- lay$segments$xend / mx
  lay$tips$x        <- lay$tips$x        / mx
  lay$nodes$x       <- lay$nodes$x       / mx
  lay
}

#' Diagonal block outlines for one partition, in plot order
#'
#' A cluster may occupy several runs when the partition comes from a tree
#' other than the reference tree (pooled results). One rectangle is drawn per
#' run and colours follow canonical cluster ids, so nothing is silently merged.
#' @noRd
.viz_blocks <- function(cid) {
  r <- rle(cid)
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  pal <- .viz_cluster_pal(max(cid))
  shapes <- lapply(seq_along(r$lengths), function(j) {
    list(type = "rect", xref = "x", yref = "y",
         x0 = starts[j] - 1.5, x1 = ends[j] - 0.5,
         y0 = starts[j] - 1.5, y1 = ends[j] - 0.5,
         line = list(color = pal[r$values[j]], width = 1.2),
         fillcolor = "rgba(0,0,0,0)")
  })
  list(shapes = shapes, colors = pal[cid],
       contiguous = length(r$lengths) == max(cid))
}

#' Heatmap hover template shared by the vector panels
#' @noRd
.viz_hover_heatmap <- function() {
  "%{y} vs %{x}<br>p = %{z:.3f}<extra></extra>"
}

#' Build the top block: square heatmap plus optional square vector tree
#' @noRd
.viz_top_block <- function(mat, tree, node_posterior = NULL, palette = "green",
                           color_bins = 20L, panel_px = 660, show_tree = TRUE,
                           with_chart = FALSE, gap_px = 26, lay = NULL,
                           tip_colors = NULL, tip_text = NULL) {
  if (!requireNamespace("plotly", quietly = TRUE))
    stop("Package 'plotly' is required. Please install: install.packages('plotly')")
  if (is.null(rownames(mat)) || is.null(colnames(mat)))
    stop("The probability matrix must carry tip labels on both margins.")
  if (!setequal(rownames(mat), tree$tip.label))
    stop("Matrix labels and tree tip labels do not match.")
  
  ntip <- length(tree$tip.label)
  geom <- .viz_geometry(panel_px, gap_px, show_tree, with_chart)
  if (is.null(lay))
    lay <- .viz_normalise_x(.tree_layout(tree, node_posterior, color_bins))
  
  plot_labels <- lay$tips$label
  orderedmat  <- mat[plot_labels, plot_labels, drop = FALSE]
  
  fig <- plotly::plot_ly(width = geom$W, height = geom$H)
  fig <- plotly::add_trace(fig,
                           type = "heatmap",
                           x = colnames(orderedmat), y = rownames(orderedmat), z = orderedmat,
                           colorscale = .viz_palette(palette), zmin = 0, zmax = 1, showscale = TRUE,
                           colorbar = list(title = list(text = "p(same)"), len = geom$cb_len,
                                           y = geom$cb_y, yanchor = "middle", thickness = 14,
                                           x = 1.005, xanchor = "left"),
                           xaxis = "x", yaxis = "y", hovertemplate = .viz_hover_heatmap())
  
  n_edge <- 0L
  if (show_tree) {
    uc <- unique(lay$segments$edge_color)
    n_edge <- length(uc)
    for (col in uc) {
      idx <- which(lay$segments$edge_color == col)
      fig <- plotly::add_trace(fig, type = "scatter", mode = "lines",
                               x = c(rbind(lay$segments$x[idx], lay$segments$xend[idx], NA)),
                               y = c(rbind(lay$segments$y[idx], lay$segments$yend[idx], NA)),
                               line = list(width = 2, color = col),
                               hoverinfo = "none", showlegend = FALSE, xaxis = "x2", yaxis = "y2")
    }
    fig <- plotly::add_trace(fig, type = "scatter", mode = "markers",
                             x = lay$nodes$x, y = lay$nodes$y,
                             marker = list(size = 4,
                                           color = vapply(lay$nodes$pp_bin, .get_pp_color, character(1))),
                             text = paste0("Node #", lay$nodes$node_id,
                                           "<br>Descendants: ", lay$nodes$n_desc, " tips",
                                           "<br>Height: ", format(round(lay$nodes$height, 4)),
                                           "<br>Posterior: ",
                                           ifelse(is.na(lay$nodes$posterior), "NA",
                                                  format(round(lay$nodes$posterior, 4), nsmall = 4))),
                             hoverinfo = "text", showlegend = FALSE, xaxis = "x2", yaxis = "y2")
    fig <- plotly::add_trace(fig, type = "scatter", mode = "markers",
                             x = lay$tips$x, y = lay$tips$y,
                             marker = list(size = 3,
                                           color = if (is.null(tip_colors)) "#3A3A3A" else tip_colors),
                             text = if (is.null(tip_text)) lay$tips$label else tip_text,
                             hoverinfo = "text", showlegend = FALSE, xaxis = "x2", yaxis = "y2")
  }
  
  lay_top <- list(
    xaxis = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                 domain = geom$map_x, side = "top",
                 range = c(-0.5, ntip - 0.5), constrain = "domain"),
    yaxis = list(title = "", showticklabels = FALSE, zeroline = FALSE,
                 domain = geom$top_y, range = c(ntip - 0.5, -0.5),
                 scaleanchor = "x", scaleratio = 1, constrain = "domain"),
    margin = geom$margin, showlegend = FALSE,
    plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF")
  if (show_tree) {
    lay_top$xaxis2 <- list(title = "", showticklabels = FALSE, zeroline = FALSE,
                           showgrid = FALSE, domain = geom$tree_x,
                           range = c(-0.05, 1.05))
    lay_top$yaxis2 <- list(title = "", showticklabels = FALSE, zeroline = FALSE,
                           showgrid = FALSE, anchor = "x2", domain = geom$top_y,
                           range = c(ntip + 0.5, 0.5))
  }
  if (!with_chart)
    lay_top$title <- list(text = "Conspecificity Probability Matrix",
                          font = list(size = 16))
  fig <- do.call(plotly::layout, c(list(fig), lay_top))
  
  list(fig = fig, lay = lay, geom = geom, plot_labels = plot_labels,
       orderedmat = orderedmat, n_edge = n_edge,
       tip_idx0 = if (show_tree) 1L + n_edge + 1L else NA_integer_)
}

#' Build slider entries, either per unique partition or aggregated by k
#' @noRd
.viz_entries <- function(p, m, b, by = c("auto", "partition", "k"),
                         max_steps = 400L) {
  by <- match.arg(by)
  k <- apply(p$partitions, 1L, max)
  U <- p$n_unique
  if (by == "auto") by <- if (U <= max_steps) "partition" else "k"
  if (by == "partition" && U > max_steps)
    stop("The posterior has ", U, " unique partitions, above 'max_steps' = ",
         max_steps, ". Use by = \"k\" to aggregate by lineage count, ",
         "or raise 'max_steps'.")
  
  if (by == "partition") {
    ord <- order(k, -p$weights)
    ent <- data.frame(row = ord, k = k[ord], weight = p$weights[ord],
                      vi = m$vi[ord], inside = b$inside[ord],
                      n_part = 1L, ball_share = NA_real_)
    ent$t_str <- vapply(ent$row, function(u) {
      pr <- p$provenance[p$provenance$row == u, , drop = FALSE]
      thr <- sort(unique(pr$threshold))
      s <- if (length(thr) == 1L) as.character(thr) else
        sprintf("%d-%d", min(thr), max(thr))
      if (length(unique(pr$tree)) > 1L)
        sprintf("%s (%d trees)", s, length(unique(pr$tree))) else s
    }, character(1))
    med_weight <- m$probability
  } else {
    ks <- sort(unique(k))
    agg <- lapply(ks, function(g) {
      rows <- which(k == g)
      w <- sum(p$weights[rows])
      rep_row <- rows[which.max(p$weights[rows])]
      share <- sum(p$weights[rows][b$inside[rows]]) / w
      data.frame(row = rep_row, k = g, weight = w, vi = m$vi[rep_row],
                 inside = share >= 0.5, n_part = length(rows), ball_share = share)
    })
    ent <- do.call(rbind, agg)
    ent$t_str <- sprintf("%d partitions", ent$n_part)
    med_weight <- ent$weight[ent$k == m$n_clusters][1L]
  }
  list(ent = ent, by = by, k = k, med_weight = med_weight)
}

#' Precompute one slider step per entry
#' @noRd
.viz_steps <- function(ent, p, m, b, colmap, plot_labels, tip_idx0, ann_static,
                       by, wmax) {
  dyw <- wmax * 0.05
  steps <- vector("list", nrow(ent))
  contiguous_all <- TRUE
  for (i in seq_len(nrow(ent))) {
    u <- ent$row[i]
    cid <- p$partitions[u, colmap]
    blk <- .viz_blocks(cid)
    contiguous_all <- contiguous_all && blk$contiguous
    
    cur <- list(list(type = "line", xref = "x3", yref = "y3 domain",
                     x0 = ent$k[i], x1 = ent$k[i], y0 = 0, y1 = 1,
                     line = list(color = "#2166AC", width = 2, dash = "dot")))
    if (is.finite(dyw) && dyw > 0)
      cur <- c(cur, list(list(
        type = "circle", xref = "x3", yref = "y3",
        x0 = ent$k[i] - 0.75, x1 = ent$k[i] + 0.75,
        y0 = ent$weight[i] - dyw, y1 = ent$weight[i] + dyw,
        line = list(color = "#2166AC", width = 2.5),
        fillcolor = "rgba(0,0,0,0)")))
    
    badge <- if (by == "k")
      sprintf("ball mass %.1f%%", 100 * ent$ball_share[i]) else
        if (ent$inside[i])
          "<span style='color:#238B45'><b>INSIDE 95% ball</b></span>" else
            "<span style='color:#7C858C'>outside ball</span>"
    
    info <- list(
      x = 0.5, y = 1.045, xref = "paper", yref = "paper", showarrow = FALSE,
      align = "center", font = list(size = 14),
      text = sprintf(
        "<b>t = %s &nbsp;|&nbsp; k = %d</b> &nbsp;|&nbsp; weight = %.4f &nbsp;|&nbsp; VI to median = %.4f nats &nbsp;|&nbsp; %s",
        ent$t_str[i], ent$k[i], ent$weight[i], ent$vi[i], badge))
    
    args1 <- list()
    if (!is.na(tip_idx0))
      args1 <- list("marker.color" = list(blk$colors),
                    "text" = list(paste0(plot_labels, "<br>Cluster: ", cid)))
    
    steps[[i]] <- list(
      method = "update", label = as.character(ent$k[i]),
      args = list(args1,
                  list(shapes = c(blk$shapes, cur),
                       annotations = c(list(info), ann_static)),
                  if (is.na(tip_idx0)) NULL else tip_idx0))
  }
  list(steps = steps, contiguous_all = contiguous_all)
}

#' Save or print the finished widget
#' @noRd
.viz_emit <- function(fig, save_html) {
  if (!is.null(save_html)) {
    if (!requireNamespace("htmlwidgets", quietly = TRUE))
      stop("Package 'htmlwidgets' is required to save HTML: install.packages('htmlwidgets')")
    dir.create(dirname(save_html), showWarnings = FALSE, recursive = TRUE)
    htmlwidgets::saveWidget(fig, file = save_html, selfcontained = TRUE)
    message("Interactive plot saved to: ", normalizePath(save_html))
  }
  if (interactive() && is.null(save_html)) print(fig)
  invisible(fig)
}
