## dedup path (partitions + reconstruct) vs current spec.probmat. LOCAL.
devtools::load_all(".")
fx <- readRDS("benchmarks/bosmina/local_k3_fixtures.rds")
complete <- function(stripped) {
  if (inherits(stripped, "multibgmyc")) { out <- lapply(stripped, complete); class(out) <- "multibgmyc"; return(out) }
  set.seed(1)
  base <- suppressMessages(bgmyc.singlephy(stripped$tree, mcmc = 200, burnin = 20, thinning = 10))
  base$par <- stripped$par
  base
}
pool <- complete(fx$B2_100_hap$obj)

canary <- function() { m <- matrix((seq_len(90000) %% 97)/97, 300, 300)
system.time(for (k in 1:60) crossprod(m))[["elapsed"]] }
c0 <- canary()
dedup <- function() { p <- bgmyc.partitions(pool); bGMYC4:::.partitions_probmat(p) }
gc(); invisible(spec.probmat(pool)); invisible(dedup())   # warmup
tc <- td <- numeric(3); pm1 <- pm2 <- NULL
for (r in 1:3) {
  if (r %% 2 == 1) {
    gc(); tc[r] <- system.time(pm1 <- spec.probmat(pool))[["elapsed"]]
    gc(); td[r] <- system.time(pm2 <- dedup())[["elapsed"]]
  } else {
    gc(); td[r] <- system.time(pm2 <- dedup())[["elapsed"]]
    gc(); tc[r] <- system.time(pm1 <- spec.probmat(pool))[["elapsed"]]
  }
}
c1 <- canary()
cat(sprintf("canary ratio: %.3f\n", c1/c0))
cat(sprintf("current spec.probmat:      %.3f s\n", median(tc)))
cat(sprintf("dedup partitions+reconstr: %.3f s\n", median(td)))
cat(sprintf("speedup current/dedup:     %.2fx\n", median(tc)/median(td)))
cat(sprintf("max abs diff: %.3e (gate 1e-10)\n", max(abs(pm1 - pm2))))