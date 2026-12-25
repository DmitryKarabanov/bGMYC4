# Regression gates after the visualization integration (Viz-1 / Viz-2).
# Run against the INSTALLED package, from the repo root:
#   setwd("C:/GEN/bGMYC4"); source("benchmarks/notes/viz_gates.R")
# Do NOT use load_all(): export_all = TRUE exposes internals and would hide
# missing exports -- exactly what these gates must catch.
# Public fixture: east10. Private fixture: Bosmina (local only, never committed).
suppressPackageStartupMessages(library(bGMYC4))
suppressPackageStartupMessages(library(plotly))

# Bind internal helpers from the installed namespace. Derived from the
# namespace, not a hand-maintained list, so it cannot drift as helpers change.
local({
  ns  <- asNamespace("bGMYC4")
  nms <- ls(ns, all.names = TRUE)
  nms <- nms[startsWith(nms, ".")]
  nms <- nms[vapply(nms, function(n) is.function(get(n, envir = ns)), logical(1))]
  for (nm in nms) assign(nm, get(nm, envir = ns), envir = globalenv())
  cat("internals bound:", length(nms), "\n")
  need <- c(".tree_layout", ".viz_normalise_x", ".viz_blocks",
            ".viz_entries", ".viz_geometry")
  miss <- setdiff(need, nms)
  if (length(miss))
    stop("Installed package lacks: ", paste(miss, collapse = ", "),
         " -- reinstall from source before running the gates.")
})

gates <- logical(0)
add <- function(nm, val) gates[[nm]] <<- isTRUE(val)

nowarn <- function(expr) {
  n <- 0L
  v <- withCallingHandlers(force(expr),
                           warning = function(w) { n <<- n + 1L; invokeRestart("muffleWarning") })
  list(value = v, n = n)
}
zf <- function(f) as.numeric(unlist(plotly::plotly_build(f)$x$attrs[[1]]$z))
tf <- function(f) as.character(unlist(plotly::plotly_build(f)$x$attrs[[1]]$text))
xyf <- function(f) {
  a <- plotly::plotly_build(f)$x$attrs[[1]]
  list(x = as.character(unlist(a$x)), y = as.character(unlist(a$y)))
}
img_src <- function(f) {
  b <- plotly::plotly_build(f)
  im <- b$x$layout$images
  if (is.null(im)) for (a in b$x$layoutAttrs) if (!is.null(a$images)) im <- a$images
  if (is.null(im)) NA_character_ else im[[1]]$source
}
sliders_of <- function(f) {
  b <- plotly::plotly_build(f)
  sl <- b$x$layout$sliders
  if (is.null(sl)) for (a in b$x$layoutAttrs) if (!is.null(a$sliders)) sl <- a$sliders
  sl
}

# ---- public fixture -------------------------------------------------------
set.seed(123)
data(east10, package = "bGMYC4")
tr <- east10[[1]]
res <- bgmyc.singlephy(tr, mcmc = 200, burnin = 20, thinning = 10)
pm <- spec.probmat(res)
ntip <- length(tr$tip.label)

trc <- ape::reorder.phylo(tr, "cladewise")
tiplab <- trc$tip.label[trc$edge[trc$edge[, 2] <= ntip, 2]]
om <- pm[tiplab, tiplab]
lev <- c("Different species (p<0.05)", "Likely different (0.05-0.5)",
         "Uncertain (0.5-0.9)", "Likely same (0.9-0.95)", "Same species (p>=0.95)")
interp <- matrix(lev[findInterval(as.vector(om), c(0.05, 0.50, 0.90, 0.95)) + 1L],
                 nrow = ntip, ncol = ntip)

a1 <- nowarn(plot.interactive.probmat(pm, tr))
a2 <- nowarn(plot.interactive.probmat(pm, tr))
add("png_mode_no_warning", a1$n == 0L && a2$n == 0L)
add("k4_z_identical", identical(zf(a1$value), as.numeric(om)))
add("k4_text_identical", identical(tf(a1$value), as.vector(interp)))
add("k4_xy_identical", identical(xyf(a1$value)$x, colnames(om)) &&
      identical(xyf(a1$value)$y, rownames(om)))
add("k4_png_deterministic", identical(img_src(a1$value), img_src(a2$value)))

pos <- nowarn(plot.interactive.probmat(pm, tr, "green", TRUE, 0.3, 1400, 1000))
add("k4_positional_compat", identical(zf(a1$value), zf(pos$value)))

vec <- nowarn(plot.interactive.probmat(pm, tr, tree_mode = "vector"))
add("vector_mode_no_warning", vec$n == 0L && inherits(vec$value, "plotly"))

# ---- private fixture: numerical layers must be untouched ------------------
mc <- readRDS("benchmarks/bosmina/mcc_comparison.rds")
rf <- spec.probmat(mc$full$pooled)
rc <- spec.probmat(mc$collapsed$pooled)
cat(sprintf("max|d probmat full| = %.3e ; collapsed = %.3e\n",
            max(abs(unclass(rf) - unclass(mc$full$pm))),
            max(abs(unclass(rc) - unclass(mc$collapsed$pm)))))
add("probmat_full_identical", identical(rf, mc$full$pm))
add("probmat_col_identical", identical(rc, mc$collapsed$pm))

p <- bgmyc.partitions(mc$full$pooled)
m <- bgmyc.median(p)
b <- bgmyc.ball(p, m)
add("anchor_U", p$n_unique == 44L && p$n_samples == 3600L)
add("anchor_median", m$n_clusters == 20L && m$row == 11L &&
      abs(m$probability - 0.135) < 5e-5 && abs(m$expected_vi - 0.1448) < 5e-5)
add("anchor_ball", abs(b$radius - 0.3762) < 5e-5 && abs(b$mass - 0.9592) < 5e-5 &&
      b$n_inside == 22L && all(b$nclust_range == c(14, 35)))

# ---- new visualization: payload integrity on real data --------------------
pp <- readRDS("benchmarks/bosmina/local_beast_pp_601.rds")
trb <- mc$full$pooled$tree
fig <- plot.interactive.partitions(p, m, b, tree = trb, probmat = mc$full$pm,
                                   node_posterior = pp)
sl <- sliders_of(fig)
add("viz_slider_present", !is.null(sl))
steps <- sl[[1]]$steps
ord <- order(apply(p$partitions, 1L, max), -p$weights)
add("viz_steps_count", length(steps) == p$n_unique)
add("viz_active_median", sl[[1]]$active == which(ord == m$row) - 1L)

lay <- .viz_normalise_x(.tree_layout(trb, pp, 20L))
colmap <- match(lay$tips$label, p$tips)
ok <- TRUE
for (i in seq_along(steps)) {
  cid <- p$partitions[ord[i], colmap]
  got <- steps[[i]]$args[[1]][["marker.color"]][[1]]
  ok <- ok && identical(as.character(got), as.character(.viz_blocks(cid)$colors))
}
add("viz_colors_match", ok)

e <- .viz_entries(p, m, b, by = "partition", max_steps = 10000L)$ent
add("viz_meta_identical", all(e$weight == p$weights[e$row]) &&
      all(e$vi == m$vi[e$row]) && all(e$inside == b$inside[e$row]))

g <- .viz_geometry(660, show_tree = TRUE, with_chart = TRUE)
add("geom_square", abs((g$map_x[2] - g$map_x[1]) * g$PW -
                         (g$top_y[2] - g$top_y[1]) * g$PH) < 1e-9)
add("geom_size", g$W == 1502 && g$H == 1130)

out_dir <- "benchmarks/notes"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- file.path(out_dir, "local_viz_mcc601.html")
invisible(plot.interactive.partitions(p, m, b, tree = trb, probmat = mc$full$pm,
                                      node_posterior = pp, save_html = out))
sz <- if (file.exists(out)) file.size(out) else 0
cat(sprintf("HTML saved: %s (%.1f MB)\n", normalizePath(out), sz / 1024^2))
add("html_export", sz > 1e6)
add("html_budget", sz < 60 * 1024^2)

cat("\n=== GATES ===\n")
for (nm in names(gates)) cat(sprintf("%s %s\n", nm, gates[[nm]]))
cat(sprintf("TOTAL %d/%d\n", sum(gates), length(gates)))
if (!all(gates)) stop("Failed gates: ", paste(names(gates)[!gates], collapse = ", "))