# benchmarks/07_bosmina_run.R — полный прогон батчами
library(bGMYC4)
trees <- readRDS("benchmarks/bosmina/trees_post_burnin_noOG.rds")
sc <- c(8, 30, 10)

cat("=== Предполётная проверка: параллелизм воспроизводим? ===\n")
sub <- trees[1:4]
a <- suppressMessages(bgmyc.multiphylo(sub, mcmc=2000, burnin=200, thinning=20,
                                       scale=sc, cores=1, seed=42))
b <- suppressMessages(bgmyc.multiphylo(sub, mcmc=2000, burnin=200, thinning=20,
                                       scale=sc, cores=4, seed=42))
cat("cores=1 vs cores=4 дают идентичные матрицы:",
    identical(spec.probmat(a), spec.probmat(b)), "\n")
rm(a, b); invisible(gc())

nb <- 8
idx <- split(seq_len(length(trees)), rep(1:nb, length.out = length(trees)))
dir.create("benchmarks/bosmina/runs", recursive = TRUE, showWarnings = FALSE)

for (k in seq_len(nb)) {
  f <- sprintf("benchmarks/bosmina/runs/batch%02d.rds", k)
  if (file.exists(f)) { cat("Батч", k, "уже готов — пропускаю\n"); next }
  t0 <- Sys.time()
  res <- suppressMessages(bgmyc.multiphylo(trees[idx[[k]]],
                                           mcmc = 50000, burnin = 5000, thinning = 50,
                                           scale = sc, cores = 24, seed = 42 + k))
  saveRDS(res, f)
  acc <- t(sapply(res, function(r) r$accept))
  cat("Батч", k, "готов за", round(difftime(Sys.time(), t0, units="mins"), 1),
      "мин | медианы acceptance:", round(apply(acc, 2, median), 3), "\n")
}
cat("Все батчи готовы.\n")