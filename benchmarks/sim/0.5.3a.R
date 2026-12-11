## ══ 0.5 · 0.5.3. Пилот S1a (shared): настройка scale + 20 реплик × 3 размера ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
o8 <- character(0); say8 <- function(...) { s <- paste0(...); cat(s, "\n"); o8 <<- c(o8, s) }
cuts <- c(0.01, 0.05, 0.1, 0.3, 0.5)
cl_point <- function(pe, seqs) { v <- integer(length(seqs)); names(v) <- seqs
for (i in seq_along(pe)) v[pe[[i]]] <- i; stopifnot(all(v > 0L)); v }
metrics <- function(tv, est) {
  est <- est[names(tv)]; tb <- table(tv, est)
  mac <- vapply(seq_len(nrow(tb)), function(r) { cc <- which.max(tb[r, ])
  pr <- tb[r, cc]/sum(tb[, cc]); rc <- tb[r, cc]/sum(tb[r, ])
  if (pr + rc == 0) 0 else 2*pr*rc/(pr + rc) }, numeric(1))
  ex <- sum(vapply(seq_len(nrow(tb)), function(r) { nz <- which(tb[r, ] > 0)
  length(nz) == 1L && sum(tb[, nz] > 0) == 1L }, logical(1)))
  list(f1 = pair_f1(tv, est), macro = mean(mac),
       ari = aricode::ARI(as.integer(factor(tv)), as.integer(factor(est))),
       exact = ex, nclust = length(unique(est))) }
oracle_f1 <- function(tr, truth) {
  h <- stats::as.hclust(tr); hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs)/2; tv <- truth[tr$tip.label]
  max(vapply(cand, function(ct) { z <- pair_f1(tv, stats::cutree(h, h = ct))
  if (is.na(z)) -1 else z }, numeric(1))) }
SC0 <- list("20" = c(0.615,49.639,3.706), "40" = c(3.100,72.344,7.695), "60" = c(2.357,42.130,8.934))
SC <- list()
for (S in c(20L, 40L, 60L)) {
  tr <- sim_s1a(S, seed = 1000L*S + 1L, crown_mode = "shared")$tree
  sc <- SC0[[as.character(S)]]; sgn <- c(-1,-1,1); prev <- NULL; a <- NULL
  for (i in 1:6) {
    set.seed(42)
    r <- suppressMessages(bgmyc.singlephy(tr, mcmc = 3000, burnin = 300, thinning = 10,
                                          py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL, scale = sc,
                                          start = NULL, likelihood = bgmyc.lik_fast))
    a <- r$accept
    if (!is.null(prev)) for (k in 1:3) if (abs(a[k]-.30) > abs(prev[k]-.30)) sgn[k] <- -sgn[k]
    prev <- a; sc <- pmax(0.05, sc * exp(sgn * 2 * (a - .30)))
  }
  SC[[as.character(S)]] <- sc
  say8("настройка S=", S, ": scale ", paste(round(sc,3), collapse="/"),
       "; accept ", paste(round(a,3), collapse="/"))
}
one_rep <- function(job) {
  S <- job$S; r <- job$r; sc <- job$scale
  s <- sim_s1a(S, seed = 1000L*S + r, crown_mode = "shared"); tr <- s$tree
  if (ape::Ntip(tr) != 601L || !ape::is.ultrametric(tr) ||
      any(tr$edge.length[tr$edge[, 2] <= 601L] == 0)) return(NULL)
  tv <- s$truth[tr$tip.label]; of <- oracle_f1(tr, s$truth)
  set.seed(2000L*S + r)
  res <- suppressMessages(bgmyc.singlephy(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                                          py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL, scale = sc,
                                          start = NULL, likelihood = bgmyc.lik_fast))
  pm <- spec.probmat(res)
  sw <- vapply(cuts, function(ct) pair_f1(tv,
                                          cl_point(suppressWarnings(bgmyc.point(pm, ct)), rownames(pm))), numeric(1))
  m <- metrics(tv, cl_point(suppressWarnings(bgmyc.point(pm, 0.05)), rownames(pm)))
  ra <- suppressMessages(checkrates(res))
  ess <- apply(res$par[, 1:3, drop = FALSE], 2, function(z) min(mcmcse::ess(z), length(z)))
  data.frame(S = S, rep = r, F1_05 = sw[2], F1_best = max(sw), cut_best = cuts[which.max(sw)],
             macro = m$macro, ARI = m$ari, exact = m$exact/S, nclust = m$nclust,
             oracle = of, gap05 = of - sw[2], gap_best = of - max(sw),
             rate_gap = median(ra[, "lambda.coal"])/median(ra[, "lambda.div"]),
             acc_py = res$accept[1], acc_pc = res$accept[2], acc_t = res$accept[3],
             ESS_th = ess[3], thr_mean = mean(res$par[, 3]),
             F1_001 = sw[1], F1_01 = sw[2], F1_1 = sw[3], F1_3 = sw[4], F1_5 = sw[5]) }
jb <- expand.grid(S = c(20L, 40L, 60L), r = 1:20)
jobs <- lapply(seq_len(nrow(jb)), function(i)
  list(S = jb$S[i], r = jb$r[i], scale = SC[[as.character(jb$S[i])]]))
cl <- parallel::makeCluster(16)
parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
parallel::clusterExport(cl, c("sim_s1a","fmt","pair_f1","cl_point","metrics",
                              "oracle_f1","one_rep","cuts"), envir = environment())
el <- system.time(rr <- parallel::parLapply(cl, jobs, one_rep))[["elapsed"]]
parallel::stopCluster(cl)
res <- do.call(rbind, rr[!vapply(rr, is.null, logical(1))])
write.csv(res, file.path(SD, "pilot_shared.csv"), row.names = FALSE)
say8("Реплик ", nrow(res), " из ", length(jobs), "; время ", round(el,1), " с")
for (S in c(20L, 40L, 60L)) {
  z <- res[res$S == S, ]
  say8("── S=", S, ": F1@0.05 медиана ", round(median(z$F1_05),4),
       " (min ", round(min(z$F1_05),4), "); оракул ", round(median(z$oracle),4),
       "; зазор@0.05 ", round(median(z$gap05),4), "; лучшая F1 ", round(median(z$F1_best),4))
  say8("   macro ", round(median(z$macro),4), "; ARI ", round(median(z$ARI),4),
       "; точно видов ", round(100*median(z$exact),1), " %; кластеров ",
       median(z$nclust), " (истина ", S, "); порог ", round(median(z$thr_mean),1))
  say8("   разрыв скоростей ", round(median(z$rate_gap),1), "; accept ",
       paste(round(c(median(z$acc_py),median(z$acc_pc),median(z$acc_t)),2), collapse="/"),
       "; ESS порога ", round(median(z$ESS_th)))
  say8("   развёртка 0.01/0.05/0.1/0.3/0.5: ", paste(round(c(median(z$F1_001),
                                                             median(z$F1_01),median(z$F1_1),median(z$F1_3),median(z$F1_5)),4), collapse=" / "))
}
writeLines(o8, file.path(SD, "step05h.txt"), useBytes = TRUE)