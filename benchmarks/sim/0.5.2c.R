## ══ 0.5 · 0.5.2c. Мультимодальность: 4 разнесённые цепи, thinning 50 ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape)})
o5 <- character(0); say5 <- function(...) { s <- paste0(...); cat(s, "\n"); o5 <<- c(o5, s) }
oracle_best <- function(tr, truth) {
  h <- stats::as.hclust(tr); hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs) / 2
  tv <- truth[tr$tip.label]; best <- -1
  for (ct in cand) { f <- pair_f1(tv, stats::cutree(h, h = ct)); if (!is.na(f) && f > best) best <- f }
  best
}
cl_from_point <- function(pe, seqs) {
  v <- integer(length(seqs)); names(v) <- seqs
  for (i in seq_along(pe)) v[pe[[i]]] <- i
  stopifnot(all(v > 0L)); v
}
fsweep <- function(pm, tv, cuts) vapply(cuts, function(ct) {
  pe <- suppressWarnings(bgmyc.point(pm, ct))
  pair_f1(tv, cl_from_point(pe, rownames(pm))) }, numeric(1))
SC <- list("20" = c(0.615, 49.639, 3.706),
           "40" = c(3.100, 72.344, 7.695),
           "60" = c(2.357, 42.130, 8.934))
cuts <- c(0.01, 0.05, 0.1, 0.3, 0.5)
rows <- list(); k <- 0
for (S in c(20L, 40L, 60L)) {
  s <- sim_s1a(S, seed = 1000L * S + 1L); tr <- s$tree; tv <- s$truth[tr$tip.label]
  oc <- oracle_best(tr, s$truth)
  say5("── S=", S, ": оракул F1=", round(oc, 4), "; scale ",
       paste(SC[[as.character(S)]], collapse = "/"))
  ch <- suppressMessages(bgmyc.chains(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                                      py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                      scale = SC[[as.character(S)]], start = NULL, nchains = 4L, seed = 42,
                                      cores = 4L, dispersed = TRUE, likelihood = bgmyc.lik_fast))
  cv <- bgmyc.convergence(ch)
  say5("   Rhat ", paste(round(cv$rhat, 3), collapse = "/"),
       "; ESS всего ", paste(round(cv$ess_total), collapse = "/"),
       "; ESS мин по цепи ", paste(round(apply(cv$per_chain_ess, 2, min)), collapse = "/"))
  for (j in seq_along(ch$chains)) {
    r <- ch$chains[[j]]; pm <- spec.probmat(r); f <- fsweep(pm, tv, cuts)
    nc <- length(suppressWarnings(bgmyc.point(pm, 0.05)))
    say5("   цепь ", j, ": порог ", round(mean(r$par[, 3]), 1),
         "; pc медиана ", round(median(r$par[, 2]), 3),
         " q90 ", round(quantile(r$par[, 2], .9), 3),
         "; py медиана ", round(median(r$par[, 1]), 3),
         "; F1 лучшая ", round(max(f), 4), "; кластеров при 0.05 ", nc)
    k <- k + 1
    rows[[k]] <- data.frame(S = S, chain = j, thr = mean(r$par[, 3]),
                            pc_med = median(r$par[, 2]), F1best = max(f), nclust05 = nc, oracle = oc)
  }
  pl <- bgmyc.pool(ch); pm <- spec.probmat(pl); f <- fsweep(pm, tv, cuts)
  ra <- suppressMessages(checkrates(pl))
  rg <- median(ra[, "lambda.coal"]) / median(ra[, "lambda.div"])
  say5("   ОБЪЕДИНЁННО: F1 ", paste(round(f, 3), collapse = " / "),
       "; лучшая ", round(max(f), 4), "; зазор ", round(oc - max(f), 4),
       "; разрыв скоростей ", round(rg, 2))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(SD, "chains_s1a.csv"), row.names = FALSE)
writeLines(o5, file.path(SD, "step05e.txt"), useBytes = TRUE)