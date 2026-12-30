#' Interactive posterior partitions: tree, heatmap and lineage-count chart
#' Builds a single self-contained widget with a square vector tree coloured by
#' clade posterior probabilities, a square conspecificity heatmap, and a chart
#' of posterior weight against the number of lineages. A slider under the
#' chart moves through the posterior: tip colours and heatmap block outlines
#' follow the selected partition, and the header reports the threshold, the
#' lineage count, the posterior weight, the VI distance to the median and
#' membership of the credible ball.
#' @param x A `"bgmycpartitions"` object from [bgmyc.partitions()].
#' @param m A `"bgmycmedian"` object for the same `p`; computed if `NULL`.
#' @param b A `"bgmycball"` object for the same `p`; computed if `NULL`.
#' @param tree A `"phylo"` object defining the tip order and the drawn topology.
#'   For pooled results this is the reference tree; partitions coming from
#'   other trees may then span several blocks, which is reported, not hidden.
#' @param probmat Optional `"bgmycprobmat"` matrix. If `NULL`, the pairwise
#'   matrix is reconstructed from the weighted partitions.
#' @param by `"auto"` (default) steps through unique partitions when their
#'   number is at most `max_steps`, otherwise aggregates by lineage count;
#'   `"partition"` and `"k"` force either behaviour.
#' @param max_steps Maximum number of slider steps in `"partition"` mode.
#' @param level Nominal mass of the credible ball when `b` is `NULL`.
#' @param node_posterior Optional numeric vector of clade posteriors, named by
#'   `tree$node.label` or positional over internal nodes. `NA` draws grey.
#' @param palette `"green"` (default), `"viridis"`, `"RdYlBu"` or `"warm"`.
#' @param color_bins Number of posterior colour bins for tree edges.
#' @param panel_px Side of each square panel in pixels.
#' @param show_tree Logical; draw the tree panel.
#' @param save_html Optional output path for a self-contained HTML file.
#' @param ... Currently unused; present for signature compatibility with the
#'   `plot` generic.
#' @return Invisibly, the `plotly` object.
#' @seealso [bgmyc.partitions()], [bgmyc.median()], [bgmyc.ball()],
#'   [plot.interactive.probmat()]
#' @examplesIf requireNamespace("plotly", quietly = TRUE)
#' set.seed(123)
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10)
#' p <- bgmyc.partitions(res)
#' plot.interactive.partitions(p, tree = east10[[1]])
#' @export plot.interactive.partitions
plot.interactive.partitions <- function(x, m = NULL, b = NULL, tree,
                                        probmat = NULL,
                                        by = c("auto", "partition", "k"),
                                        max_steps = 400L, level = 0.95,
                                        node_posterior = NULL,
                                        palette = "green", color_bins = 20L,
                                        panel_px = 660, show_tree = TRUE,
                                        save_html = NULL, ...) {
  p <- x
  if (!inherits(p, "bgmycpartitions"))
    stop("'p' must be a 'bgmycpartitions' object (see bgmyc.partitions()).")
  if (!inherits(tree, "phylo")) stop("'tree' must be a 'phylo' object.")
  if (is.null(m)) m <- bgmyc.median(p)
  if (!inherits(m, "bgmycmedian"))
    stop("'m' must be a 'bgmycmedian' object (see bgmyc.median()).")
  if (length(m$vi) != p$n_unique) stop("'m' does not match 'p'.")
  if (is.null(b)) b <- bgmyc.ball(p, m, level = level)
  if (!inherits(b, "bgmycball"))
    stop("'b' must be a 'bgmycball' object (see bgmyc.ball()).")
  if (length(b$inside) != p$n_unique) stop("'b' does not match 'p'.")
  
  if (is.null(probmat)) probmat <- .partitions_probmat(p)
  
  lay <- .viz_normalise_x(.tree_layout(tree, node_posterior, color_bins))
  plot_labels <- lay$tips$label
  colmap <- match(plot_labels, p$tips)
  
  ent <- .viz_entries(p, m, b, by = by, max_steps = max_steps)
  E <- ent$ent
  wmax <- max(E$weight)
  kmin <- min(E$k); kmax <- max(E$k)
  
  i_med <- which(E$row == m$row)
  if (!length(i_med)) i_med <- which(E$k == m$n_clusters)[1L]
  
  cid_med <- p$partitions[E$row[i_med], colmap]
  blk_med <- .viz_blocks(cid_med)
  
  top <- .viz_top_block(probmat, tree, node_posterior, palette, color_bins,
                        panel_px, show_tree, with_chart = TRUE, lay = lay,
                        tip_colors = if (show_tree) blk_med$colors else NULL,
                        tip_text = if (show_tree)
                          paste0(plot_labels, "<br>Cluster: ", cid_med) else NULL)
  
  ann_static <- list(list(
    xref = "paper", yref = "paper", x = 0, y = top$geom$legend_y,
    xanchor = "left", showarrow = FALSE, font = list(size = 12),
    text = paste0(
      "<span style='color:#238B45'>&#9679;</span> inside ball",
      "&nbsp;&nbsp;<span style='color:#AEB6BD'>&#9679;</span> outside",
      "&nbsp;&nbsp;&#9679; posterior weight",
      "&nbsp;&nbsp;<span style='color:#B2182B'>&#9679;</span> VI median",
      "&nbsp;&nbsp;<span style='color:#2166AC'>&#9474;</span> current",
      sprintf("&nbsp;&nbsp;&nbsp;ball radius = %.4f nats", b$radius))))
  
  st <- .viz_steps(E, p, m, b, colmap, plot_labels, top$tip_idx0,
                   ann_static, ent$by, wmax)
  if (!st$contiguous_all)
    message("Some partitions span several blocks on the reference tree ",
            "(expected for pooled posteriors); each run is outlined separately.")
  
  med <- st$steps[[i_med]]
  fig <- top$fig
  
  hov <- sprintf("k = %d<br>weight = %.4f<br>VI = %.4f nats<br>%s",
                 E$k, E$weight, E$vi,
                 if (ent$by == "k") sprintf("%d partitions", E$n_part) else
                   ifelse(E$inside, "inside ball", "outside ball"))
  for (grp in list(list(sel = !E$inside, col = "#AEB6BD"),
                   list(sel =  E$inside, col = "#238B45"))) {
    s <- grp$sel
    if (!any(s)) next
    fig <- plotly::add_trace(fig, type = "scatter", mode = "lines",
                             x = c(rbind(E$k[s], E$k[s], NA)),
                             y = c(rbind(rep(0, sum(s)), E$weight[s], NA)),
                             line = list(width = 2, color = grp$col), opacity = 0.5,
                             hoverinfo = "none", showlegend = FALSE, xaxis = "x3", yaxis = "y3")
    fig <- plotly::add_trace(fig, type = "scatter", mode = "markers",
                             x = E$k[s], y = E$weight[s], text = hov[s], hoverinfo = "text",
                             marker = list(size = 9, color = grp$col,
                                           line = list(width = 0.8, color = "#FFFFFF")),
                             showlegend = FALSE, xaxis = "x3", yaxis = "y3")
  }
  fig <- plotly::add_trace(fig, type = "scatter", mode = "markers",
                           x = m$n_clusters, y = ent$med_weight,
                           marker = list(size = 16, color = "#B2182B",
                                         line = list(width = 1.2, color = "#FFFFFF")),
                           text = sprintf("VI median<br>k = %d<br>weight = %.4f",
                                          m$n_clusters, ent$med_weight),
                           hoverinfo = "text", showlegend = FALSE, xaxis = "x3", yaxis = "y3")
  
  fig <- plotly::layout(fig,
                        margin = top$geom$margin,
                        xaxis3 = list(title = list(text = "Number of lineages (k)",
                                                   font = list(size = 13), standoff = 6),
                                      anchor = "y3", side = "bottom", domain = c(0, 1),
                                      range = c(kmin - 1, kmax + 1), zeroline = FALSE,
                                      gridcolor = "#EDEFF2", tickfont = list(size = 11), ticklen = 3),
                        yaxis3 = list(title = list(text = "Posterior weight", font = list(size = 12)),
                                      anchor = "x3", side = "left", domain = top$geom$chart_y,
                                      range = c(0, wmax * 1.18), gridcolor = "#EDEFF2",
                                      zeroline = FALSE, tickfont = list(size = 10)),
                        shapes = med$args[[2]]$shapes,
                        annotations = med$args[[2]]$annotations,
                        sliders = list(list(
                          active = i_med - 1L, x = 0, len = 1, y = top$geom$slider_y,
                          pad = list(t = 0, b = 0),
                          bgcolor = "#F1F7F2", bordercolor = "#A1D99B", borderwidth = 1,
                          activebgcolor = "#74C476", tickcolor = "#A1D99B", ticklen = 0,
                          font = list(size = 10, color = "#3F4A44"),
                          currentvalue = list(prefix = "k = ", font = list(size = 15, color = "#1B3B24")),
                          transition = list(duration = 0), steps = st$steps)))
  
  .viz_emit(fig, save_html)
}
