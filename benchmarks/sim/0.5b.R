## ══ 0.5 · Пробник: свободная / сжатая λ_c по видам против общей ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape)})
o9 <- character(0); say9 <- function(...) { s <- paste0(...); cat(s, "\n"); o9 <<- c(o9, s) }
desc_tips <- function(tr) {
  nt <- ape::Ntip(tr); e <- ape::reorder.phylo(tr, "postorder")$edge
  d <- vector("list", nt + tr$Nnode)
  for (i in seq_len(nt)) d[[i]] <- i
  for (k in seq_len(nrow(e))) d[[e[k,1]]] <- c(d[[e[k,1]]], d[[e[k,2]]]); d }
part_at <- function(tr, dat, ti, D) {
  nt <- ape::Ntip(tr); cl <- integer(nt); mr <- dat$mrca.nodes[[ti]]
  for (i in seq_along(mr)) cl[D[[nt + mr[i]]]] <- i
  sg <- which(cl == 0L); if (length(sg)) cl[sg] <- length(mr) + seq_along(sg)
  names(cl) <- tr$tip.label; cl }
KAP <- c(0, 0.1, 0.5, 1, 2, 5, 1e6)
for (S in c(20L, 40L, 60L)) {
  s <- sim_s1a(S, seed = 1000L*S + 1L, crown_mode = "stem"); tr <- s$tree
  tv <- s$truth[tr$tip.label]; dat <- bgmyc.dataprep(tr); D <- desc_tips(tr)
  x <- dat$internod; NE <- length(x); tis <- 2:length(dat$n)
  f1s <- vapply(tis, function(ti) { zz <- pair_f1(tv, part_at(tr,dat,ti,D)[names(tv)])
  if (is.na(zz)) -1 else zz }, numeric(1))
  orc <- which.max(f1s)
  M <- matrix(NA_real_, length(tis), 1 + 2*length(KAP))
  for (r in seq_along(tis)) {
    ti <- tis[r]; n <- dat$n[[ti]]; if (n < 1L) next
    mat <- dat$list.i.mat[[ti]]; sn <- dat$list.s.nod[[ti]]
    mp <- mat^c(rep(1, n), 1); mp[mat == 0] <- 0
    expo <- as.numeric(mp %*% x); ev <- rowSums(sn)
    ec <- expo[seq_len(n)]; vc <- ev[seq_len(n)]
    ly <- ev[n+1] / expo[n+1]; if (!is.finite(ly) || ly <= 0) next
    lp <- sum(vc) / sum(ec)
    bs <- as.numeric(crossprod(mp, c(rep(lp, n), ly)))
    if (any(bs <= 0)) next
    M[r, 1] <- sum(log(bs) - bs*x) - 0.5*2*log(NE)
    for (j in seq_along(KAP)) {
      b <- KAP[j] * median(ec); a <- lp * b
      lj <- ifelse(ec + b > 0, (vc + a)/(ec + b), 0)
      bv <- as.numeric(crossprod(mp, c(lj, ly)))
      if (any(bv <= 0)) next
      ll <- sum(log(bv) - bv*x); df <- 1 + sum(ec/(ec + b))
      M[r, 1 + j] <- ll                      # сырое
      M[r, 1 + length(KAP) + j] <- ll - 0.5*df*log(NE)   # с штрафом
    }
  }
  say9("── S=", S, " [stem]: ОРАКУЛ порог ", tis[orc], " (= видов), F1 ", round(f1s[orc],4))
  nm <- c("общая+BIC", paste0("k=", KAP, " сырое"), paste0("k=", KAP, "+BIC"))
  for (cidx in seq_len(ncol(M))) {
    if (all(is.na(M[,cidx]))) next
    b <- which.max(M[,cidx]); ti <- tis[b]
    say9("   ", format(nm[cidx], width=16), ": порог ", ti, "; видов ", ti,
         "; F1 ", round(f1s[b],4))
  }
}
writeLines(o9, file.path(SD, "probe_lambda.txt"), useBytes = TRUE)