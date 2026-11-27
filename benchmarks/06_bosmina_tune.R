library(bGMYC4)
trees <- readRDS("benchmarks/bosmina/trees_post_burnin_noOG.rds")
tr <- trees[[1]]; rm(trees); invisible(gc())

sc <- c(8, 30, 10)          # py: крупнее шаги; pc: мельче; t: средне
ch <- lapply(1:4, function(i) {
  set.seed(100 + i)
  bgmyc.singlephy(tr, mcmc = 50000, burnin = 5000, thinning = 50, scale = sc)
})

nm <- c("py", "pc", "t")
cat("=== Acceptance по цепям ===\n")
print(round(t(sapply(ch, function(r) r$accept)), 3))

if (requireNamespace("mcmcse", quietly = TRUE)) {
  cat("\n=== ESS по цепям (py, pc, t) ===\n")
  e <- t(sapply(ch, function(r) apply(r$par[, 1:3], 2, mcmcse::ess)))
  colnames(e) <- nm; print(round(e))
}

rhat1 <- function(vs) {                      # классический Gelman-Rubin
  n <- length(vs[[1]])
  W <- mean(sapply(vs, var)); B <- n * var(sapply(vs, mean))
  sqrt(((n - 1)/n * W + B/n) / W)
}
cat("\n=== R-hat по 4 цепям (цель < 1.05) ===\n")
for (j in 1:3) cat(nm[j], ":", round(rhat1(lapply(ch, function(r) r$par[, j])), 3), "\n")

cat("\n=== Порог t по цепям ===\n")
for (i in 1:4) {
  x <- ch[[i]]$par[, 3]
  cat(i, ": среднее", round(mean(x), 1), "| 95%",
      paste(round(quantile(x, c(.025, .975)), 1), collapse = " - "), "\n")
}