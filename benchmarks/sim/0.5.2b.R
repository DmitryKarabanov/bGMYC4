## ══ 0.5 · 0.5.2b. Настройка scale + диагностика на оракульном пороге ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape)})
o4 <- character(0); say4 <- function(...) { s <- paste0(...); cat(s, "\n"); o4 <<- c(o4, s) }

oracle_best <- function(tr, truth) {
  h <- stats::as.hclust(tr); hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs) / 2
  tv <- truth[tr$tip.label]; best <- -1; bc <- cand[1]
  for (ct in cand) { f <- pair_f1(tv, stats::cutree(h, h = ct))
  if (!is.na(f) && f > best) { best <- f; bc <- ct } }
  list(f1 = best, cut = bc)
}
cl_from_point <- function(pe, seqs) {
  v <- integer(length(seqs)); names(v) <- seqs
  for (i in seq_along(pe)) v[pe[[i]]] <- i
  stopifnot(all(v > 0L)); v
}
rate_at <- function(dat, ti, p = 1) {
  n <- dat$n[[ti]]; if (n < 1L) return(NA_real_)
  M <- dat$list.i.mat[[ti]]; S <- dat$list.s.nod[[ti]]; x <- dat$internod
  lc <- sum(S[seq_len(n), , drop = FALSE]) / sum(M[seq_len(n), , drop = FALSE]^p %*% x)
  ly <- sum(S[n + 1, ]) / sum(M[n + 1, ]^p %*% x)
  lc / ly
}
chain <- function(tr, sc, m, seed = 42) {
  set.seed(seed)
  suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = m %/% 10,
                                   thinning = max(1L, m %/% 300), py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
                                   t1 = 2, t2 = NULL, scale = sc, start = NULL, likelihood = bgmyc.lik_fast))
}
cuts <- c(0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5)
rows <- list(); k <- 0
for (S in c(20L, 40L, 60L)) {
  s <- sim_s1a(S, seed = 1000L * S + 1L); tr <- s$tree
  tv <- s$truth[tr$tip.label]; oc <- oracle_best(tr, s$truth)
  dat <- bgmyc.dataprep(tr)
  ages <- sort(ape::branching.times(tr), decreasing = TRUE)
  ti_or <- max(2L, min(length(ages), which.min(abs(ages - oc$cut))))
  say4("── S=", S, ": оракул F1=", round(oc$f1, 4), "; порог оракула ≈ индекс ", ti_or,
       "; разрыв скоростей НА ОРАКУЛЕ = ", round(rate_at(dat, ti_or), 2))
  sc <- c(3, 5, 10); sgn <- c(-1, -1, 1); prev <- NULL
  for (i in 1:6) {
    a <- chain(tr, sc, 3000)$accept
    if (!is.null(prev)) for (j in 1:3)
      if (abs(a[j] - .30) > abs(prev[j] - .30)) sgn[j] <- -sgn[j]
    prev <- a
    say4("   раунд ", i, ": accept ", paste(round(a, 3), collapse = "/"),
         " -> scale ", paste(round(sc, 3), collapse = "/"))
    sc <- pmax(0.05, sc * exp(sgn * 2 * (a - .30)))
  }
  r <- chain(tr, sc, 50000)
  ess <- apply(r$par[, 1:3, drop = FALSE], 2, function(z) min(mcmcse::ess(z), length(z)))
  pm <- spec.probmat(r)
  sw <- vapply(cuts, function(ct) pair_f1(tv,
                                          cl_from_point(suppressWarnings(bgmyc.point(pm, ct)), rownames(pm))), numeric(1))
  nc <- vapply(cuts, function(ct) length(suppressWarnings(bgmyc.point(pm, ct))), integer(1))
  ra <- suppressMessages(checkrates(r))
  k <- k + 1
  rows[[k]] <- data.frame(S = S, scale1 = sc[1], scale2 = sc[2], scale3 = sc[3],
                          acc_py = r$accept[1], acc_pc = r$accept[2], acc_t = r$accept[3],
                          ESS_py = ess[1], ESS_pc = ess[2], ESS_th = ess[3],
                          F1_05 = sw[3], F1_best = max(sw), cut_best = cuts[which.max(sw)],
                          oracle_F1 = oc$f1, gap_best = oc$f1 - max(sw),
                          rate_chain = median(ra[, "lambda.coal"]) / median(ra[, "lambda.div"]),
                          rate_oracle = rate_at(dat, ti_or), thr_mean = mean(r$par[, 3]), thr_oracle = ti_or)
  say4("   ИТОГ scale ", paste(round(sc, 3), collapse = "/"),
       "; accept ", paste(round(r$accept, 3), collapse = "/"),
       "; ESS ", paste(round(ess), collapse = "/"))
  say4("   F1 при 0.05 = ", round(sw[3], 4), "; лучшая F1 = ", round(max(sw), 4),
       " при cutoff ", cuts[which.max(sw)], "; оракул ", round(oc$f1, 4),
       "; зазор ", round(oc$f1 - max(sw), 4))
  say4("   развёртка F1: ", paste(round(sw, 3), collapse = " / "))
  say4("   кластеров:   ", paste(nc, collapse = " / "), " (истина ", S, ")")
  say4("   порог цепи ", round(mean(r$par[, 3]), 1), " vs оракул ", ti_or,
       "; разрыв скоростей цепи ", round(rows[[k]]$rate_chain, 2))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(SD, "tune_s1a.csv"), row.names = FALSE)
writeLines(o4, file.path(SD, "step05d.txt"), useBytes = TRUE)