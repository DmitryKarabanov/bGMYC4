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
FID <- "S40_r2"
tr <- get_tree(unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds")))))
NN <- tr$Nnode; truth <- truth_from_labels(tr$tip.label)
tc <- read.csv(file.path(SD, "tune_s1a.csv"))
sc <- as.numeric(tc[tc$S == 40, c("scale1", "scale2", "scale3")])
cat("scale:", paste(signif(sc, 5), collapse = " / "), "; Nnode =", NN, "\n")
t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
jobs <- list(); i <- 0L
for (kp in c(Inf, 0)) for (j in 1:4) { i <- i + 1L
jobs[[i]] <- list(kappa = kp, t0 = t0s[j], seed = 2400L + j) }
one <- function(job) {
  set.seed(job$seed)
  lk <- function(p, d) lik_ps(p, d, job$kappa)
  bgmyc.singlephy(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                  py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                  scale = sc, start = c(1, 1, job$t0), likelihood = lk)
}
cl <- parallel::makeCluster(8L)
parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(bGMYC4)); NULL })
parallel::clusterExport(cl, c("rates_ps", "lik_ps", "tr", "sc"), envir = globalenv())
res <- parallel::parLapply(cl, jobs, one)
parallel::stopCluster(cl)
ORC <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))[[FID]]
key <- function(r) paste(r, collapse = ",")
out <- list()
for (kp in c(Inf, 0)) {
  ch <- structure(res[vapply(jobs, function(z) identical(z$kappa, kp), logical(1))],
                  class = "multibgmyc")
  cat(sprintf("\n── kappa=%s ── по-цепные t_med: %s\n", kp,
              paste(vapply(ch, function(r) median(r[["par"]][, 3]), numeric(1)), collapse = " / ")))
  p <- bgmyc.partitions(ch); m <- bgmyc.median(p); med <- p$partitions[m$row, ]
  b <- bgmyc.ball(p, m, 0.95); tv <- truth[p$tips]
  orc <- ORC[["partition"]][p$tips]; rw <- match(key(orc), apply(p$partitions, 1, key))
  cat(sprintf("k_post=%d F1=%.4f VI=%.4f | r95=%.4f mass=%.4f modal_mass=%.4f\n",
              max(med), pair_f1(tv, med), VI(tv, med), b$radius, b$mass, b$median_mass))
  cat(sprintf("шар: k %d..%d, U=%d | оракул k=%d: %s\n",
              b$nclust_range[1], b$nclust_range[2], p$n_unique, max(orc),
              if (is.na(rw)) "разбиение НЕ встречается в апостериоре"
              else if (b$inside[rw]) "ВНУТРИ шара" else "вне шара"))
  print(tryCatch(summary(ch), error = function(e) paste("summary:", conditionMessage(e))))
  out[[as.character(kp)]] <- list(k = max(med), F1 = pair_f1(tv, med), r95 = b$radius)
}
saveRDS(res, file.path(SD, "local_s24d_chains_S40_r2.rds"))
g <- out[["Inf"]]
cat(sprintf("\nВОРОТА kappa=Inf: k_post=%d (ждём 23), F1=%.4f (ждём 0.6109)\n", g$k, g$F1))
stopifnot(g$k == 23L, abs(g$F1 - 0.610929416661711) < 0.01)
cat("ВОРОТА ПРОЙДЕНЫ\n")
