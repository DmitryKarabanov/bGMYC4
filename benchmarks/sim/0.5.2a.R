## ══ 0.5 · 0.5.2a. Пилот S1a: GMYC против оракула ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
out3 <- character(0); say3 <- function(...) { s <- paste0(...); cat(s, "\n"); out3 <<- c(out3, s) }

metrics <- function(tv, est) {
  est <- est[names(tv)]; tb <- table(tv, est)
  mac <- vapply(seq_len(nrow(tb)), function(r) {
    cc <- which.max(tb[r, ]); pr <- tb[r, cc] / sum(tb[, cc]); rc <- tb[r, cc] / sum(tb[r, ])
    if (pr + rc == 0) 0 else 2 * pr * rc / (pr + rc) }, numeric(1))
  ex <- sum(vapply(seq_len(nrow(tb)), function(r) {
    nz <- which(tb[r, ] > 0); length(nz) == 1L && sum(tb[, nz] > 0) == 1L }, logical(1)))
  list(f1 = pair_f1(tv, est), macro = mean(mac),
       ari = aricode::ARI(as.integer(factor(tv)), as.integer(factor(est))),
       exact = ex, nclust = length(unique(est)))
}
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
one_rep <- function(job) {
  S <- job$S; r <- job$r
  s <- sim_s1a(S, seed = 1000L * S + r); tr <- s$tree
  if (ape::Ntip(tr) != 601L || !ape::is.ultrametric(tr)) return(NULL)
  tv <- s$truth[tr$tip.label]; oc <- oracle_best(tr, s$truth)
  set.seed(2000L * S + r)
  res <- suppressMessages(bgmyc.singlephy(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                                          py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                          scale = c(3, 5, 10), start = NULL, likelihood = bgmyc.lik_fast))
  pm <- spec.probmat(res); nw <- 0L
  pe <- withCallingHandlers(bgmyc.point(pm, 0.05),
                            warning = function(w) { nw <<- nw + 1L; invokeRestart("muffleWarning") })
  m <- metrics(tv, cl_from_point(pe, rownames(pm)))
  sw <- vapply(c(0.001, 0.01, 0.05, 0.1), function(ct)
    pair_f1(tv, cl_from_point(suppressWarnings(bgmyc.point(pm, ct)), rownames(pm))), numeric(1))
  ra <- suppressMessages(checkrates(res))
  ess <- apply(res$par[, 1:3, drop = FALSE], 2, function(z) min(mcmcse::ess(z), length(z)))
  data.frame(S = S, rep = r, F1 = m$f1, macro = m$macro, ARI = m$ari,
             exact = m$exact / S, nclust = m$nclust, oracle_F1 = oc$f1, gap = oc$f1 - m$f1,
             rate_gap = median(ra[, "lambda.coal"]) / median(ra[, "lambda.div"]),
             acc_py = res$accept[1], acc_pc = res$accept[2], acc_t = res$accept[3],
             ESS_th = ess[3], warn = nw, thr_mean = mean(res$par[, 3]),
             F1_001 = sw[1], F1_01 = sw[2], F1_05 = sw[3], F1_1 = sw[4])
}
jb <- expand.grid(S = c(20L, 40L, 60L), r = 1:20)
jobs <- lapply(seq_len(nrow(jb)), function(i) list(S = jb$S[i], r = jb$r[i]))
cl <- parallel::makeCluster(16)
parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
parallel::clusterExport(cl, c("sim_s1a", "fmt", "pair_f1", "metrics", "oracle_best",
                              "cl_from_point", "one_rep"), envir = environment())
el <- system.time(rr <- parallel::parLapply(cl, jobs, one_rep))[["elapsed"]]
parallel::stopCluster(cl)
res <- do.call(rbind, rr[!vapply(rr, is.null, logical(1))])
write.csv(res, file.path(SD, "pilot_s1a.csv"), row.names = FALSE)
say3("Реплик: ", nrow(res), " из ", length(jobs), "; время ", round(el, 1), " с")
for (S in c(20L, 40L, 60L)) {
  z <- res[res$S == S, ]
  say3("── S=", S, ": F1 медиана ", round(median(z$F1), 4),
       "; оракул ", round(median(z$oracle_F1), 4),
       "; ЗАЗОР медиана ", round(median(z$gap), 4), " (max ", round(max(z$gap), 4), ")")
  say3("   macro ", round(median(z$macro), 4), "; ARI ", round(median(z$ARI), 4),
       "; точно видов ", round(100 * median(z$exact), 1), " %",
       "; кластеров ", median(z$nclust), " (истина ", S, ")")
  say3("   разрыв скоростей ", round(median(z$rate_gap), 1),
       "; accept ", paste(round(c(median(z$acc_py), median(z$acc_pc), median(z$acc_t)), 2), collapse = "/"),
       "; ESS порога ", round(median(z$ESS_th)), "; предупреждений связи ", sum(z$warn))
  say3("   развёртка F1 по cutoff 0.001/0.01/0.05/0.1: ",
       paste(round(c(median(z$F1_001), median(z$F1_01), median(z$F1_05), median(z$F1_1)), 4),
             collapse = " / "))
}
writeLines(out3, file.path(SD, "step05c.txt"), useBytes = TRUE)