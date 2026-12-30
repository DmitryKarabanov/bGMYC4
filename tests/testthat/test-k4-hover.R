# К4: hovertemplate-подсказка в plot.interactive.probmat.
# Новый путь: %{x}/%{y}/%{z:.3f} + матрица интерпретаций из 5 интернированных строк
# (атрибут text). Пороги интерпретации обязаны побитово совпадать со старым ifelse.

k4_levels <- c("Different species (p<0.05)",
               "Likely different (0.05-0.5)",
               "Uncertain (0.5-0.9)",
               "Likely same (0.9-0.95)",
               "Same species (p>=0.95)")

k4_tpl <- paste0("<b>%{y}</b> vs <b>%{x}</b><br>",
                 "Probability: %{z:.3f}<br>",
                 "Interpretation: %{text}<extra></extra>")

k4_ordered <- function(pm, tr) {
  n <- length(tr$tip.label)
  tr <- ape::reorder.phylo(tr, order = "cladewise")
  edge <- tr$edge[which(tr$edge[, 2] < (n + 1)), ]
  tl <- tr$tip.label[edge[, 2]]
  om <- pm[tl, tl]
  om[, tl, drop = FALSE]
}

test_that("K4: hovertemplate + 5-level text matrix; z bitwise intact", {
  skip_if_not_installed("plotly")
  set.seed(42)
  tr <- ape::rcoal(12)
  pm <- matrix(stats::runif(144), 12, 12,
               dimnames = list(tr$tip.label, tr$tip.label))
  pm <- (pm + t(pm)) / 2
  diag(pm) <- 1
  # безвредное предупреждение par() при show_tree=FALSE (тот же артефакт, что в «до»)
  p <- suppressWarnings(plot.interactive.probmat(pm, tr, show_tree = FALSE))
  d <- plotly::plotly_build(p)$x$data[[1]]
  om <- k4_ordered(pm, tr)
  
  expect_identical(d$hovertemplate, k4_tpl)
  expect_true(is.null(d$hoverinfo))
  expect_true(is.matrix(d$z))
  # z побитово: размеры + значения; as.vector снимает атрибуты, которые у
  # собранного слепка отличаются от сырой матрицы
  expect_identical(dim(d$z), dim(om))
  expect_identical(as.vector(d$z), as.vector(om))
  expect_true(is.matrix(d$text))
  expect_identical(dim(d$text), dim(om))
  expect_true(all(unlist(d$text) %in% k4_levels))
  expect_identical(d$zmin, 0)
  expect_identical(d$zmax, 1)
})

test_that("K4: interpretation thresholds match legacy ifelse exactly", {
  skip_if_not_installed("plotly")
  set.seed(7)
  tr <- ape::rcoal(15)
  vals <- c(0, 0.02, 0.049999, 0.05, 0.25, 0.499999, 0.5, 0.75,
            0.899999, 0.9, 0.93, 0.949999, 0.95, 0.999, 1)
  pm <- matrix(rep(vals, length.out = 225), 15, 15,
               dimnames = list(tr$tip.label, tr$tip.label))
  diag(pm) <- 1
  p <- suppressWarnings(plot.interactive.probmat(pm, tr, show_tree = FALSE))
  d <- plotly::plotly_build(p)$x$data[[1]]
  om <- k4_ordered(pm, tr)
  pv <- as.vector(om)
  # намеренно дублируем СТАРУЮ конструкцию: тест фиксирует контракт порогов
  legacy <- ifelse(pv >= 0.95, "Same species (p>=0.95)",
                   ifelse(pv >= 0.90, "Likely same (0.9-0.95)",
                          ifelse(pv >= 0.50, "Uncertain (0.5-0.9)",
                                 ifelse(pv >= 0.05, "Likely different (0.05-0.5)",
                                        "Different species (p<0.05)"))))
  expect_identical(as.vector(d$text), legacy)
})
