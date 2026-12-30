SD <- "C:/GEN/bGMYC4/benchmarks/sim"
fid <- "S40_r2"                      # ← единственный параметр
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
lik <- getFromNamespace("bgmyc.lik", "bGMYC4")
orc <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))[[fid]]
ch <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", fid, ".rds"))))
r1 <- ch[[1]]; tr <- r1[["tree"]]
dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
truth <- truth_from_labels(tr$tip.label)
mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                            class = "singlebgmyc")
stopifnot(identical(bgmyc.partitions(r1)$partitions,
                    bgmyc.partitions(mk(r1[["par"]]))$partitions))
pa  <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
prow <- function(t) pa$partitions[map[[as.character(t)]], ]
kof  <- function(t) max(prow(t))
f1of <- function(t) pair_f1(truth[pa$tips], prow(t))
LO <- c(0, 0); HI <- c(1.5, 2)
sweep <- function(idx, start) {
  p <- start; v <- rep(-Inf, length(tv)); pp <- matrix(NA_real_, length(tv), 2)
  for (i in idx) {
    o <- optim(p, function(q) lik(c(q[1], q[2], tv[i]), dp), method = "L-BFGS-B",
               lower = LO, upper = HI, control = list(fnscale = -1, maxit = 200))
    p <- o$par; v[i] <- o$value; pp[i, ] <- o$par
  }
  list(v = v, pp = pp)
}
a <- sweep(seq_along(tv), c(1, 1)); b <- sweep(rev(seq_along(tv)), c(0.2, 1.8))
prof <- pmax(a$v, b$v)
pars <- a$pp; tk <- a$v >= b$v; pars[!tk, ] <- b$pp[!tk, , drop = FALSE]
P  <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
ii <- unique(round(seq(1, nrow(P), length.out = 300)))
ll <- vapply(ii, function(i) lik(P[i, 1:3], dp), numeric(1))
g <- min(prof[match(P[ii, 3], tv)] - ll)
cat("страж профиль>=цепь: мин запас", g, "\n"); stopifnot(g > -1e-6)
f1s <- vapply(tv, f1of, numeric(1)); ks <- vapply(tv, kof, numeric(1))
im <- which.max(prof); io <- which.max(f1s); tm <- as.integer(round(median(P[, 3])))
cat(sprintf("%s\nML:        t=%d k=%d F1=%.4f L=%.3f (py=%.3f pc=%.3f)\n",
            fid, tv[im], ks[im], f1s[im], prof[im], pars[im,1], pars[im,2]))
cat(sprintf("медиана:   t=%d k=%d F1=%.4f L=%.3f\n", tm, kof(tm), f1of(tm), prof[match(tm,tv)]))
cat(sprintf("лучший F1: t=%d k=%d F1=%.4f L=%.3f | dL=%.3f нат\n",
            tv[io], ks[io], f1s[io], prof[io], prof[im] - prof[io]))
cat(sprintf("оракул 2.3a: k=%d F1=%.4f | расхождение F1=%.3g\n",
            orc[["k_oracle"]], orc[["F1_oracle"]], abs(f1s[io] - orc[["F1_oracle"]])))
o <- order(prof, decreasing = TRUE)[1:8]
print(data.frame(t = tv[o], k = ks[o], F1 = round(f1s[o],4), L = round(prof[o],3)),
      row.names = FALSE)
third <- vapply(o, function(i) optim(c(1.4, 0.3),
                                     function(q) lik(c(q[1], q[2], tv[i]), dp), method = "L-BFGS-B",
                                     lower = LO, upper = HI, control = list(fnscale = -1, maxit = 200))$value, numeric(1))
cat("третий старт топ-8: макс улучшение", max(third - prof[o]), "\n")
cat("расхождение проходов >1e-6:", sum(abs(a$v - b$v) > 1e-6), "из", length(tv), "\n")
saveRDS(list(prof = prof, pars = pars, tv = tv, f1 = f1s, k = ks),
        file.path(SD, paste0("s24i_fix_", fid, ".rds")))