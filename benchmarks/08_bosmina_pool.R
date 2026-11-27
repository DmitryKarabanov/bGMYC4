# benchmarks/08_bosmina_pool.R — пулинг и устойчивость 100/200/400/800
library(bGMYC4)
batches <- lapply(sprintf("benchmarks/bosmina/runs/batch%02d.rds", 1:8), readRDS)

combine <- function(bs) {
  x <- do.call(c, lapply(bs, function(b) { class(b) <- NULL; b }))
  class(x) <- "multibgmyc"; x
}

mats <- list(); info <- list()
for (k in c(1, 2, 4, 8)) {
  obj <- combine(batches[1:k])
  thr <- unlist(lapply(obj, function(r) r$par[, 3]), use.names = FALSE)
  mats[[as.character(k * 100)]] <- spec.probmat(obj)
  info[[as.character(k * 100)]] <- data.frame(
    trees = length(obj), thr_mean = mean(thr),
    q025 = unname(quantile(thr, .025)), q975 = unname(quantile(thr, .975)))
  cat("Деревьев:", length(obj), "| порог: среднее", round(mean(thr), 1),
      "| 95%", paste(round(quantile(thr, c(.025, .975)), 1), collapse = " - "), "\n")
}

full <- mats[["800"]]
cat("\n=== Устойчивость матрицы относительно полного пула (800) ===\n")
for (nm in names(mats)) {
  d <- abs(mats[[nm]] - full)
  cat(nm, ": макс |Δ| =", round(max(d), 4), "| средняя |Δ| =", round(mean(d), 5),
      "| доля пар с |Δ| > 0.05 =", round(mean(d > 0.05), 4), "\n")
}

cat("\n=== Число кластеров при разных cutoff ===\n")
cuts <- c(0.001, 0.01, 0.05, 0.5)
tab <- sapply(mats, function(m)
  sapply(cuts, function(p) length(suppressMessages(suppressWarnings(bgmyc.point(m, p))))))
rownames(tab) <- paste0("cutoff=", cuts); print(tab)

if (requireNamespace("mcmcse", quietly = TRUE)) {
  cat("\n=== ESS по всем 800 деревьям ===\n")
  e <- t(sapply(combine(batches), function(r) apply(r$par[, 1:3], 2, mcmcse::ess)))
  colnames(e) <- c("py", "pc", "t"); print(round(apply(e, 2, summary)))
  cat("Доля деревьев с ESS(t) < 200:", round(mean(e[, "t"] < 200), 3), "\n")
}

saveRDS(mats, "benchmarks/bosmina/probmats_by_ntrees.rds")
saveRDS(do.call(rbind, info), "benchmarks/bosmina/threshold_by_ntrees.rds")