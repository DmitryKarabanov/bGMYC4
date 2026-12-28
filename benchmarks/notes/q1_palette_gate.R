## Q1 palette gate. Compare the heatmap colour spec (colors or colorscale),
## not the full plotly object (environments / widget ids differ across builds).
arm <- "B"                      # A already frozen
devtools::load_all(".")
data(east10)
set.seed(42)
res <- suppressMessages(bgmyc.singlephy(east10[[1]], mcmc = 1000, burnin = 100, thinning = 10))
pm <- spec.probmat(res)
objs <- list()
for (pal in c("green", "viridis", "RdYlBu", "warm")) {
  objs[[pal]] <- plot.interactive.probmat(pm, east10[[1]], palette = pal,
                                          tree_mode = "png", show_tree = FALSE,
                                          save_html = tempfile(fileext = ".html"))
}
colorspec_of <- function(p) {
  bb <- plotly::plotly_build(p)
  for (tr in bb$x$attrs) {
    if (identical(tr$type, "heatmap")) {
      cs <- if (!is.null(tr$colors)) tr$colors else tr$colorscale
      if (is.null(cs))
        stop("no colors/colorscale; heatmap fields: ", paste(names(tr), collapse = ", "))
      return(cs)
    }
  }
  stop("no heatmap trace")
}
bb <- plotly::plotly_build(objs[["green"]])
for (tr in bb$x$attrs) if (identical(tr$type, "heatmap"))
  cat("heatmap trace fields:", paste(names(tr), collapse = ", "), "\n")
tag <- file.path("benchmarks", "notes", paste0("q1_palette_", arm, ".rds"))
saveRDS(objs, tag); cat("saved:", tag, "\n")
if (arm == "B") {
  a <- readRDS(file.path("benchmarks", "notes", "q1_palette_A.rds"))
  ok <- vapply(names(objs), function(nm)
    identical(colorspec_of(objs[[nm]]), colorspec_of(a[[nm]])), logical(1))
  print(ok); stopifnot(all(ok)); cat("COLOR SPEC IDENTICAL x4\n")
}

