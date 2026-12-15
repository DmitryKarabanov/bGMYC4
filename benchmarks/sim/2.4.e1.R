SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape); library(parallel) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
VI <- getFromNamespace(".vi", "bGMYC4")
rates_ps <- function(params, data, kappa) {
  ti <- as.integer(params[3]); n <- data$n[[ti]]
  mat <- data$list.i.mat[[ti]]; sv <- data$list.s.nod[[ti]]; x <- data$internod
  p <- c(rep(params[2], n), params[1]); mp <- mat^p; mp[mat == 0] <- 0
  idx <- seq_len(n)
  Dc <- if (n) as.numeric(mp[idx, , drop = FALSE] %*% x) else numeric(0)
  Ec <- if (n) as.numeric(rowSums(sv[idx, , drop = FALSE])) else numeric(0)
  Dy <- sum(mp[n + 1, ] * x); Ey <- sum(sv[n + 1, ])
  if (Dy <= 0 || (n && any(Dc <= 0))) return(NULL)
  l0 <- if (n) sum(Ec) / sum(Dc) else NA_real_
  lc <- if (!is.finite(kappa)) rep(l0, n) else (kappa + Ec) / (kappa / l0 + Dc)
  list(b = as.numeric(t(mp) %*% c(lc, Ey / Dy)), x = x)
}
lik_ps <- function(params, data, kappa) {
  ti <- as.integer(params[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(-Inf)
  r <- rates_ps(params, data, kappa); if (is.null(r)) return(-Inf)
  if (any(r$b <= 0)) return(-Inf)
  o <- sum(log(r$b) - r$b * r$x); if (is.finite(o)) o else -Inf
}
rhat_basic <- function(mat) {          # mat: итерации × цепи
  n <- nrow(mat); cm <- colMeans(mat); gm <- mean(cm)
  B <- n * stats::var(cm); W <- mean(apply(mat, 2, stats::var))
  sqrt(((n - 1)/n * W + B/n) / W)
}
FID <- "S40_r2"
tr <- get_tree(unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds")))))
NN <- tr$Nnode; truth <- truth_from_labels(tr$tip.label)
tc <- read.csv(file.path(SD, "tune_s1a.csv"))
sc <- as.numeric(tc[tc$S == 40, c("scale1", "scale2", "scale3")])
t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
one <- function(job) {
  set.seed(job$seed)
  lk <- function(p, d) lik_ps(p, d, job$kappa)
  bgmyc.singlephy(tr, mcmc = 200000, burnin = 20000, thinning = 50,
                  py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                  scale = sc, start = c(1, 1, job$t0), likelihood = lk)
}
jobs <- lapply(1:4, function(j) list(kappa = 0, t0 = t0s[j], seed = 2400L + j))
cl <- parallel::makeCluster(4L)
parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(bGMYC4)); NULL })
parallel::clusterExport(cl, c("rates_ps", "lik_ps", "tr", "sc"), envir = globalenv())
res0 <- parallel::parLapply(cl, jobs, one)
parallel::stopCluster(cl)
saveRDS(res0, file.path(SD, "local_s24e_chains_S40_r2_k0_200k.rds"))

ORCpart <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))[[FID]][["partition"]]
metrics <- function(chains) {
  ch <- structure(chains, class = "multibgmyc")
  p <- bgmyc.partitions(ch); m <- bgmyc.median(p)
  med <- p$partitions[m$row, ]; tv <- truth[p$tips]; orc <- ORCpart[p$tips]
  b <- bgmyc.ball(p, m, 0.95)
  list(k = max(med), F1 = pair_f1(tv, med), VI_truth = VI(tv, med),
       VI_oracle = VI(med, orc), r95 = b$radius, median_mass = p$weights[m$row],
       U = p$n_unique, tmed = sapply(chains, function(r) median(r[["par"]][, 3])))
}
ess_t0 <- sapply(res0, function(r) mcmcse::ess(r[["par"]][, 3]))
rhat0  <- rhat_basic(do.call(cbind, lapply(res0, function(r) r[["par"]][, 3])))
m0 <- metrics(res0)
cat("κ=0 @200k: t_med по цепям", paste(m0$tmed, collapse = "/"),
    "| ESS_th", paste(round(ess_t0), collapse = "/"), "| Rhat_t", round(rhat0, 4), "\n")
stopifnot(all(ess_t0 >= 400), rhat0 < 1.01)
cat("ВОРОТА κ=0 @200k ПРОЙДЕНЫ: ESS>=400, Rhat<1.01\n")

resINF <- readRDS(file.path(SD, "local_s24d_chains_S40_r2.rds"))[1:4]   # κ=∞ @50k
mI <- metrics(resINF)
tab <- data.frame(
  arm = c("Inf@50k", "0@200k"),
  k_post = c(mI$k, m0$k), F1_truth = c(mI$F1, m0$F1),
  VI_truth = c(mI$VI_truth, m0$VI_truth), VI_oracle = c(mI$VI_oracle, m0$VI_oracle),
  r95 = c(mI$r95, m0$r95), median_mass = c(mI$median_mass, m0$median_mass), U = c(mI$U, m0$U))
cat("оракул: k =", max(ORCpart), "\n"); print(tab, row.names = FALSE, digits = 4)