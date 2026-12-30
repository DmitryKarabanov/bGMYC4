SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
stopifnot(requireNamespace("aricode", quietly = TRUE))
macro_f1 <- function(truth, pred) {
  tb <- table(truth, pred); rs <- rowSums(tb); cs <- colSums(tb)
  mean(vapply(seq_len(nrow(tb)), function(i) {
    if (rs[i] == 0) return(0)
    pr <- tb[i, ] / cs; rc <- tb[i, ] / rs[i]
    f <- ifelse(pr + rc > 0, 2 * pr * rc / (pr + rc), 0); max(f)
  }, numeric(1)))
}
rate_gap <- function(par, data) {
  g <- vapply(seq_len(nrow(par)), function(i) {
    ti <- as.integer(par[i, 3])
    if (ti < 2 || ti > length(data$n)) return(NA_real_)
    n <- data$n[[ti]]; if (n == 0) return(NA_real_)
    mat <- data$list.i.mat[[ti]]; sv <- data$list.s.nod[[ti]]; x <- data$internod
    p <- c(rep(par[i, 2], n), par[i, 1]); mp <- mat^p; mp[mat == 0] <- 0
    Dy <- sum(mp[n + 1, ] * x); Ey <- sum(sv[n + 1, ])
    if (Dy <= 0 || Ey <= 0) return(NA_real_)
    Dc <- as.numeric(mp[seq_len(n), , drop = FALSE] %*% x)
    Ec <- as.numeric(rowSums(sv[seq_len(n), , drop = FALSE]))
    if (any(Dc <= 0) || sum(Dc) <= 0) return(NA_real_)
    (sum(Ec) / sum(Dc)) / (Ey / Dy)
  }, numeric(1))
  stats::median(g, na.rm = TRUE)
}
fx <- readRDS(file.path(SD, "s4", "fixtures.rds"))
tc <- read.csv(file.path(SD, "tune_s1a.csv"))
for (nm in c(names(fx)[1], names(fx)[5])) {
  z <- fx[[nm]]; tr <- z$tree; truth <- z$truth
  sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
  set.seed(42)
  res <- bgmyc.singlephy(tr, mcmc = 1000, burnin = 200, thinning = 10,
                         py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                         scale = sc)
  par <- res[["par"]]
  dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  tt <- truth[pa$tips]
  f1s <- vapply(tv, function(t) pair_f1(tt, prow(t)), numeric(1))
  io <- which.max(f1s); orc <- setNames(pa$partitions[io, ], pa$tips)
  p <- bgmyc.partitions(res); m <- bgmyc.median(p)
  med <- p$partitions[m$row, ]; tvv <- truth[p$tips]; oc <- orc[p$tips]
  b <- bgmyc.ball(p, m, 0.95)
  VI <- getFromNamespace(".vi", "bGMYC4"); EB <- getFromNamespace(".ess_bulk", "bGMYC4")
  eb <- vapply(1:4, function(k) EB(par[, k]), numeric(1))
  cols <- list(
    name = nm, base = z$base, cell = z$cell, S = z$S, S_obs = z$S_obs,
    n_tips = ape::Ntip(tr), k_post = max(med),
    F1 = pair_f1(tvv, med), macroF1 = macro_f1(tvv, med),
    ARI = aricode::ARI(as.integer(factor(tvv)), as.integer(factor(med))),
    bias = max(med) - z$S_obs, F1_best = f1s[io], k_best = max(orc),
    gap_oracle = f1s[io] - pair_f1(tvv, med), VI_truth = VI(tvv, med),
    VI_oracle = VI(med, oc), r95 = b$radius, median_mass = b$median_mass,
    median_exact = isTRUE(m$exact), U = p$n_unique,
    cover_truth = VI(tvv, med) <= b$radius, orc_in_ball = VI(med, oc) <= b$radius,
    rate_gap = rate_gap(par, dp), t_med = stats::median(par[, 3]),
    ESS_min = min(eb), ESS_t = eb[3], ess_ok = all(is.finite(eb) & eb >= 400),
    n_samples = nrow(par))
  L <- vapply(cols, length, integer(1))
  cat("\n==", nm, "==  (показаны только столбцы с длиной != 1)\n")
  bad <- data.frame(col = names(L), len = L)[L != 1, , drop = FALSE]
  if (nrow(bad) == 0) cat("все столбцы длины 1 — data.frame должен строиться\n") else print(bad)
  cat("io =", io, "| anyNA(f1s) =", anyNA(f1s), "| U =", p$n_unique,
      "| n_samples =", nrow(par), "\n")
}

