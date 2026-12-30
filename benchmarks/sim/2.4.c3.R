SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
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
TB <- data.frame(fixture = c("S20_r1", "S40_r2", "S40_r1"),
                 k_ref = c(9L, 22L, 40L),
                 F1_ref = c(0.703276157561508, 0.607767162589843, 0.998292583452576),
                 dL_ref = c(18.6970646603631, 13.5594018337006, 6.20303044312914))
LO <- c(0, 0); HI <- c(1.5, 2); rows <- list(); ir <- 0L
for (i in seq_len(nrow(TB))) {
  fid <- TB$fixture[i]
  ch <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", fid, ".rds"))))
  tr <- get_tree(ch); dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  truth <- truth_from_labels(tr$tip.label)
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  stopifnot(identical(bgmyc.partitions(ch[[1]])$partitions,
                      bgmyc.partitions(mk(ch[[1]][["par"]]))$partitions))
  pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  ks  <- vapply(tv, function(t) max(prow(t)), numeric(1))
  f1s <- vapply(tv, function(t) pair_f1(truth[pa$tips], prow(t)), numeric(1))
  io <- which.max(f1s); loc <- list()
  for (kp in c(0, 1, Inf)) {
    sw <- function(idx, st) { p <- st; v <- rep(-Inf, length(tv))
    for (j in idx) { o <- optim(p, function(q) lik_ps(c(q[1], q[2], tv[j]), dp, kp),
                                method = "L-BFGS-B", lower = LO, upper = HI,
                                control = list(fnscale = -1, maxit = 200))
    p <- o$par; v[j] <- o$value }; v }
    prof <- pmax(sw(seq_along(tv), c(1, 1)), sw(rev(seq_along(tv)), c(0.2, 1.8)))
    im <- which.max(prof); ir <- ir + 1L
    rows[[ir]] <- data.frame(fixture = fid, kappa = kp, t_ml = tv[im], k_ml = ks[im],
                             F1_ml = f1s[im], k_best = ks[io], F1_best = f1s[io], dL_best = prof[im] - prof[io])
    loc[[length(loc) + 1L]] <- rows[[ir]]
    cat(sprintf("%s kappa=%-4s: k_ml=%3d F1=%.4f | лучший k=%d F1=%.4f | dL=%.2f\n",
                fid, kp, ks[im], f1s[im], ks[io], f1s[io], prof[im] - prof[io]))
  }
  L <- do.call(rbind, loc); g <- L[!is.finite(L$kappa), ]
  stopifnot(length(unique(L$F1_best)) == 1L, g$k_ml == TB$k_ref[i],
            abs(g$F1_ml - TB$F1_ref[i]) < 1e-9, abs(g$dL_best - TB$dL_ref[i]) < 1e-6)
  cat(sprintf("  ВОРОТА %s: kappa=Inf воспроизвёл 2.4-i — OK\n", fid))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(SD, "s24c_kappa_m21e.csv"), row.names = FALSE)
ok <- tab[tab$fixture == "S40_r1", ]
cat("успех-контроль S40_r1: min F1 =", min(ok$F1_ml),
    "; просадка =", TB$F1_ref[3] - min(ok$F1_ml), "\n")