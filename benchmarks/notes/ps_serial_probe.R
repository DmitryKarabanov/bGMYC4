## PSOCK serialization probe. LOCAL measurement, no package changes.
## Fresh R session, working directory = package root.

devtools::load_all(".")
suppressPackageStartupMessages(library(ape))
data(east10)

canary <- function() {
  m <- matrix((seq_len(90000) %% 97) / 97, 300, 300)
  system.time(for (k in 1:60) crossprod(m))[["elapsed"]]
}
can0 <- canary()

mb    <- function(x) length(serialize(x, NULL)) / 1e6
ser_rt <- function(x, reps)
  system.time(for (k in seq_len(reps)) unserialize(serialize(x, NULL)))[["elapsed"]] / reps

## payload M: 100-tree pool from public east10
pool <- east10[rep(seq_along(east10), 10)]
M_mb <- mb(pool); M_rt <- ser_rt(pool, 20)

## payload D: 601-tip dat (real MCC if found, else coalescent stand-in)
find601 <- function(x, d = 0) {
  if (d > 6) return(NULL)
  if (inherits(x, "phylo")) {
    if (length(x$tip.label) == 601L) return(x) else return(NULL)
  }
  if (is.list(x)) for (el in x) {
    r <- find601(el, d + 1); if (!is.null(r)) return(r)
  }
  NULL
}
tree601 <- NULL; src601 <- "rcoal(601) stand-in"
fxfile <- "benchmarks/bosmina/local_k3_fixtures.rds"
if (file.exists(fxfile)) {
  t <- find601(readRDS(fxfile))
  if (!is.null(t)) { tree601 <- t; src601 <- "local_k3_fixtures.rds" }
}
if (is.null(tree601)) { set.seed(1); tree601 <- ape::rcoal(601) }
dat601 <- bgmyc.dataprep(tree601)
D_mb <- mb(dat601); D_rt <- ser_rt(dat601, 2)

## paired fat vs thin over a real PSOCK cluster
psock_M <- function(pool, cores, R) {
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  invisible(parallel::clusterEvalQ(cl, { library(bGMYC4); NULL }))
  invisible(parallel::parLapplyLB(cl, 1:4, function(i) i))
  fe <- new.env(parent = baseenv()); fe$pool <- pool
  fat  <- function(i) length(pool[[i]]$tip.label); environment(fat) <- fe
  thin <- function(x) length(x$tip.label);        environment(thin) <- baseenv()
  tf <- tt <- numeric(R); rf <- rt <- NULL
  for (r in seq_len(R)) {
    arms <- if (r %% 2 == 1) c("fat", "thin") else c("thin", "fat")
    for (a in arms) {
      gc()
      if (a == "fat")
        tf[r] <- system.time(rf <- parallel::parLapplyLB(cl, seq_along(pool), fat))[["elapsed"]]
      else
        tt[r] <- system.time(rt <- parallel::parLapplyLB(cl, pool, thin))[["elapsed"]]
    }
  }
  stopifnot(identical(rf, rt))
  c(fat = median(tf), thin = median(tt))
}

psock_D <- function(dat, tree, ntasks, cores, R) {
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  invisible(parallel::clusterEvalQ(cl, { library(bGMYC4); NULL }))
  invisible(parallel::parLapplyLB(cl, 1:4, function(i) i))
  fe <- new.env(parent = baseenv()); fe$dat <- dat
  fat  <- function(i) dat$n; environment(fat) <- fe
  thin <- function(tr) { d <- bGMYC4::bgmyc.dataprep(tr); d$n }
  environment(thin) <- baseenv()
  tf <- tt <- numeric(R); rf <- rt <- NULL
  for (r in seq_len(R)) {
    arms <- if (r %% 2 == 1) c("fat", "thin") else c("thin", "fat")
    for (a in arms) {
      gc()
      if (a == "fat")
        tf[r] <- system.time(rf <- parallel::parLapplyLB(cl, seq_len(ntasks), fat))[["elapsed"]]
      else
        tt[r] <- system.time(rt <- parallel::parLapplyLB(cl, rep(list(tree), ntasks), thin))[["elapsed"]]
    }
  }
  stopifnot(identical(rf, rt))
  c(fat = median(tf), thin = median(tt))
}

pM <- psock_M(pool, cores = 4, R = 3)
pD <- psock_D(dat601, tree601, ntasks = 4, cores = 4, R = 2)

## representative end-to-end (today, same session)
gc()
E_M <- system.time(suppressMessages(bgmyc.multiphylo(
  pool, mcmc = 50000, burnin = 5000, thinning = 50, cores = 16, seed = 42)))[["elapsed"]]
gc()
E_D <- system.time(suppressMessages(bgmyc.chains(
  tree601, mcmc = 50000, burnin = 5000, thinning = 50,
  nchains = 4, cores = 4, seed = 42)))[["elapsed"]]

can1 <- canary()
savedM <- max(0, pM["fat"] - pM["thin"])
savedD <- max(0, pD["fat"] - pD["thin"])

cat("\n=== PSOCK serialization probe ===\n")
cat(sprintf("canary: start %.2fs end %.2fs ratio %.3f\n", can0, can1, can1 / can0))
cat(sprintf("M payload: %d trees, %.1f MB, ser+unser %.3f s/call\n", length(pool), M_mb, M_rt))
cat(sprintf("D payload: 601 tips (%s), dat %.1f MB, ser+unser %.2f s/call\n", src601, D_mb, D_rt))
cat(sprintf("M psock: fat %.2fs thin %.2fs saved %.2fs (100 tasks, cores 4)\n", pM["fat"], pM["thin"], savedM))
cat(sprintf("D psock: fat %.2fs thin %.2fs saved %.2fs (4 tasks, cores 4)\n", pD["fat"], pD["thin"], savedD))
cat(sprintf("E_M 100x50k cores16: %.1fs -> overhead ~%.1f%%\n", E_M, 100 * savedM / E_M))
cat(sprintf("E_D 601 4x50k cores4: %.1fs -> overhead ~%.1f%%\n", E_D, 100 * savedD / E_D))
if (can1 / can0 > 1.5) cat("WARNING: noisy background (canary > 1.5) - repeat on a quiet machine\n")

saveRDS(list(can0 = can0, can1 = can1, M_mb = M_mb, M_rt = M_rt,
             D_mb = D_mb, D_rt = D_rt, src601 = src601, pM = pM, pD = pD,
             E_M = E_M, E_D = E_D),
        "benchmarks/notes/ps_serial_probe_results.rds")
cat("saved: benchmarks/notes/ps_serial_probe_results.rds\n")