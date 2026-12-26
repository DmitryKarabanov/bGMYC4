SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
s <- sim_s1a(40L, N = 601L, seed = 40601L)
tr <- s$tree; dp <- bGMYC4::bgmyc.dataprep(tr); NN <- tr$Nnode; tv <- 2:NN
truth <- truth_from_labels(tr$tip.label)
mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                            class = "singlebgmyc")
pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
prow <- function(t) pa$partitions[map[[as.character(t)]], ]
ks  <- vapply(tv, function(t) max(prow(t)), numeric(1))
f1s <- vapply(tv, function(t) pair_f1(truth[pa$tips], prow(t)), numeric(1))
io <- which.max(f1s)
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
LO <- c(0, 0); HI <- c(1.5, 2); rows <- list(); i <- 0L
for (kp in c(0, 1, 10, Inf)) {
  sw <- function(idx, st) { p <- st; v <- rep(-Inf, length(tv))
  for (j in idx) { o <- optim(p, function(q) lik_ps(c(q[1], q[2], tv[j]), dp, kp),
                              method = "L-BFGS-B", lower = LO, upper = HI,
                              control = list(fnscale = -1, maxit = 200))
  p <- o$par; v[j] <- o$value }; v }
  prof <- pmax(sw(seq_along(tv), c(1, 1)), sw(rev(seq_along(tv)), c(0.2, 1.8)))
  im <- which.max(prof); i <- i + 1L
  rows[[i]] <- data.frame(kappa = kp, t_ml = tv[im], k_ml = ks[im], F1_ml = f1s[im],
                          k_best = ks[io], F1_best = f1s[io], dL_best = prof[im] - prof[io])
  cat(sprintf("kappa=%-4s: t_ml=%3d k_ml=%3d F1=%.4f | лучший k=%d F1=%.4f | dL=%.2f\n",
              kp, tv[im], ks[im], f1s[im], ks[io], f1s[io], prof[im] - prof[io]))
}
tab <- do.call(rbind, rows)
stopifnot(length(unique(tab$F1_best)) == 1L, length(unique(tab$k_best)) == 1L)
g <- tab[!is.finite(tab$kappa), ]
stopifnot(g$k_ml == 7L, abs(g$F1_ml - 0.352987114408434) < 1e-9,
          abs(g$dL_best - 27.24357598811) < 1e-6)
cat("ВОРОТА: F1_best постоянен, kappa=Inf воспроизвёл контроль — OK\n")
write.csv(tab, file.path(SD, "s24c_kappa_40601.csv"), row.names = FALSE)