library(bGMYC4)
trees <- readRDS("benchmarks/bosmina/trees_post_burnin_noOG.rds")
tr <- trees[[1]]; rm(trees); invisible(gc())

run <- function(sc) {
  set.seed(42)
  bgmyc.singlephy(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                  scale = c(20, 10, sc))
}
report <- function(r, nm) {
  t <- r$par[, 3]
  cat(nm, "| accept:", paste(round(r$accept, 3), collapse = " "), "\n")
  cat("   t: среднее", round(mean(t), 1),
      "| 95% квантили", paste(round(quantile(t, c(.025, .975)), 1), collapse = " - "),
      "| уникальных:", length(unique(t)), "\n")
  if (requireNamespace("mcmcse", quietly = TRUE))
    cat("   ESS(t):", round(mcmcse::ess(t)), "\n")
}
a <- run(5);  report(a, "scale_t = 5 (дефолт)")
b <- run(20); report(b, "scale_t = 20")