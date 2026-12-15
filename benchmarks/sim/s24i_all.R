SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
lik <- getFromNamespace("bgmyc.lik", "bGMYC4")
ORC <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))
FIX <- c("S20_r1","S20_r2","S40_r1","S40_r2","S60_r1","S60_r2")
LO <- c(0, 0); HI <- c(1.5, 2); rows <- list()
for (k in seq_along(FIX)) {
  fid <- FIX[k]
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
  fp <- file.path(SD, paste0("s24i_fix_", fid, ".rds"))
  if (file.exists(fp)) {
    z <- readRDS(fp); prof <- z$prof; pars <- z$pars; cat(fid, ": профиль из кэша\n")
  } else {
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
    P <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
    ii <- unique(round(seq(1, nrow(P), length.out = 300)))
    ll <- vapply(ii, function(i) lik(P[i, 1:3], dp), numeric(1))
    g <- min(prof[match(P[ii, 3], tv)] - ll)
    cat(fid, ": страж мин запас", g, "\n"); stopifnot(g > -1e-6)
    saveRDS(list(prof = prof, pars = pars, tv = tv), fp)
  }
  f1s <- vapply(tv, f1of, numeric(1)); ks <- vapply(tv, kof, numeric(1))
  P <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
  tm <- as.integer(round(median(P[, 3]))); im <- which.max(prof); io <- which.max(f1s)
  Fo <- ORC[[fid]][["F1_oracle"]]; Fm <- f1s[im]; Fp <- f1of(tm)
  v <- if (Fo - Fm <= 0.02 && abs(Fm - Fp) <= 0.02) "насыщена (ML~оракул)"
  else if (Fo - Fm >= 0.05 && abs(Fm - Fp) <= 0.02) "L сам не находит"
  else if (Fo - Fm <= 0.02 && Fm - Fp >= 0.05) "L находит, апостериор теряет"
  else "смешанно"
  rows[[k]] <- data.frame(fixture = fid, t_ml = tv[im], k_ml = ks[im], F1_ml = Fm,
                          py_ml = pars[im,1], pc_ml = pars[im,2], t_med = tm, k_post = kof(tm), F1_post = Fp,
                          t_best = tv[io], k_best = ks[io], F1_best = f1s[io], dL_best = prof[im] - prof[io],
                          dF1_oracle = abs(f1s[io] - Fo), verdict = v)
  cat(sprintf("%s: ML k=%d F1=%.4f | мед k=%d F1=%.4f | лучший F1=%.4f | dL=%.2f -> %s\n",
              fid, ks[im], Fm, kof(tm), Fp, f1s[io], prof[im] - prof[io], v))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(SD, "s24i_profile_all.csv"), row.names = FALSE)
print(tab, row.names = FALSE, digits = 4)

SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
VI  <- getFromNamespace(".vi", "bGMYC4")
tab <- read.csv(file.path(SD, "s24i_profile_all.csv"))
ORC <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))
rows <- list()
for (i in seq_len(nrow(tab))) {
  fid <- tab$fixture[i]
  ch <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", fid, ".rds"))))
  tr <- ch[[1]][["tree"]]; dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  truth <- truth_from_labels(tr$tip.label)
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  pa  <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  tvv <- truth[pa$tips]
  pml <- pa$partitions[map[[as.character(tab$t_ml[i])]], ]
  p   <- bgmyc.partitions(ch); m <- bgmyc.median(p)
  med <- p$partitions[m$row, ]
  orc <- ORC[[fid]][["partition"]][pa$tips]
  stopifnot(abs(pair_f1(tvv, orc) - ORC[[fid]][["F1_oracle"]]) < 1e-12)
  rows[[i]] <- data.frame(fixture = fid, S = ORC[[fid]][["S_true"]],
                          k_ml = tab$k_ml[i], k_post = max(med), k_orc = max(orc),
                          F1_ml = tab$F1_ml[i], F1_post = tab$F1_post[i],
                          F1_orc = ORC[[fid]][["F1_oracle"]],
                          VI_ml = VI(tvv, pml), VI_post = VI(tvv, med), VI_orc = VI(tvv, orc),
                          dL_best = tab$dL_best[i])
  cat(sprintf("%s: k %d/%d/%d | F1 %.4f/%.4f/%4f | VI %.4f/%.4f/%.4f\n",
              fid, tab$k_ml[i], max(med), max(orc),
              tab$F1_ml[i], tab$F1_post[i], ORC[[fid]][["F1_oracle"]],
              VI(tvv, pml), VI(tvv, med), VI(tvv, orc)))
}
t2 <- do.call(rbind, rows)
write.csv(t2, file.path(SD, "s24i_vi_view.csv"), row.names = FALSE)
print(t2, row.names = FALSE, digits = 4)
