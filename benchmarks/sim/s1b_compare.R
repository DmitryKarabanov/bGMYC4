## ══ 0.5 · S1b.2. Полное 601 против коллапса 220 с разворачиванием ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate_b.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
oC <- character(0); sayC <- function(...) { z <- paste0(...); cat(z, "\n"); oC <<- c(oC, z) }
pair_f1 <- function(a, b) { tb <- table(a, b); tp <- sum(choose(tb, 2))
pa <- sum(choose(rowSums(tb), 2)); pb <- sum(choose(colSums(tb), 2))
if (pa == 0 || pb == 0) return(NA_real_)
pr <- tp/pb; rc <- tp/pa; if (pr + rc == 0) 0 else 2*pr*rc/(pr + rc) }
metrics <- function(tv, est) { est <- est[names(tv)]; tb <- table(tv, est)
mac <- vapply(seq_len(nrow(tb)), function(r) { cc <- which.max(tb[r, ])
pr <- tb[r, cc]/sum(tb[, cc]); rc <- tb[r, cc]/sum(tb[r, ])
if (pr + rc == 0) 0 else 2*pr*rc/(pr + rc) }, numeric(1))
ex <- sum(vapply(seq_len(nrow(tb)), function(r) { nz <- which(tb[r, ] > 0)
length(nz) == 1L && sum(tb[, nz] > 0) == 1L }, logical(1)))
list(f1 = pair_f1(tv, est), macro = mean(mac),
     ari = aricode::ARI(as.integer(factor(tv)), as.integer(factor(est))),
     exact = ex, nclust = length(unique(est))) }
cl_point <- function(pe, sq) { v <- integer(length(sq)); names(v) <- sq
for (i in seq_along(pe)) v[pe[[i]]] <- i; stopifnot(all(v > 0L)); v }
expand_part <- function(cl, map) { v <- unname(cl[map]); names(v) <- names(map); v }
oracle_hap <- function(tr, truth) { h <- stats::as.hclust(tr); hs <- sort(unique(h$height))
cd <- hs[-length(hs)] + diff(hs)/2; tv <- truth[tr$tip.label]
max(vapply(cd, function(ct) { z <- pair_f1(tv, stats::cutree(h, h = ct))
if (is.na(z)) -1 else z }, numeric(1))) }
run_one <- function(tr, sc, seed, m = 50000) { set.seed(seed)
  suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = m %/% 10,
                                   thinning = if (m >= 50000) 50 else 10, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
                                   t1 = 2, t2 = NULL, scale = sc, start = NULL, likelihood = bgmyc.lik_fast)) }
tune <- function(tr, sc0) { sc <- sc0; sgn <- c(-1,-1,1); prev <- NULL; a <- NULL
for (i in 1:6) { a <- run_one(tr, sc, 42, 3000)$accept
if (!is.null(prev)) for (k in 1:3) if (abs(a[k]-.30) > abs(prev[k]-.30)) sgn[k] <- -sgn[k]
prev <- a; sc <- pmax(0.05, sc * exp(sgn * 2 * (a - .30))) }
list(scale = sc, accept = a) }
SC0 <- list(full = list("20"=c(0.6,75,2.1), "40"=c(1.4,190,2.5), "60"=c(2.3,67,3.9)),
            hap  = list("20"=c(1,50,3),     "40"=c(2,80,4),     "60"=c(3,60,5)))
SC <- list()
for (S in c(20L, 40L, 60L)) {
  s <- sim_s1b(S, seed = 3000L*S + 1L); SC[[as.character(S)]] <- list()
  for (lev in c("full","hap")) {
    tr <- if (lev == "full") s$full else s$hap
    z <- tune(tr, SC0[[lev]][[as.character(S)]])
    SC[[as.character(S)]][[lev]] <- z$scale
    sayC("настройка S=", S, " [", lev, "]: scale ", paste(round(z$scale,3), collapse="/"),
         "; accept ", paste(round(z$accept,3), collapse="/")) } }
saveRDS(SC, file.path(SD, "scale_s1b.rds"))
one_rep <- function(job) {
  S <- job$S; r <- job$r; s <- sim_s1b(S, seed = 3000L*S + r)
  tv <- s$truth_ind; orc <- oracle_hap(s$hap, s$truth_hap); out <- list()
  for (lev in c("full","hap")) {
    tr <- if (lev == "full") s$full else s$hap
    res <- run_one(tr, job$sc[[lev]], 2000L*S + r)
    pm <- spec.probmat(res)
    cl <- cl_point(suppressWarnings(bgmyc.point(pm, 0.05)), rownames(pm))
    est <- if (lev == "full") cl[names(tv)] else expand_part(cl, s$map)[names(tv)]
    m <- metrics(tv, est); ra <- suppressMessages(checkrates(res))
    out[[lev]] <- data.frame(S = S, rep = r, level = lev, F1 = m$f1, macro = m$macro,
                             ARI = m$ari, exact = m$exact/S, nclust = m$nclust, oracle = orc, gap = orc - m$f1,
                             lam_c = median(ra[, "lambda.coal"]), lam_y = median(ra[, "lambda.div"]),
                             rate_gap = median(ra[, "lambda.coal"])/median(ra[, "lambda.div"]),
                             thr = mean(res$par[,3]), thr_sd = sd(res$par[,3]),
                             ESS_th = min(mcmcse::ess(res$par[,3]), nrow(res$par)), acc_t = res$accept[3]) }
  do.call(rbind, out) }
jobs <- lapply(seq_len(60), function(i) { S <- c(20L,40L,60L)[((i-1) %% 3) + 1]
r <- ((i-1) %/% 3) + 1L
list(S = S, r = r, sc = SC[[as.character(S)]]) })
cl <- parallel::makeCluster(16)
parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
parallel::clusterExport(cl, c("sim_s1b","fmt","pend","emit_ph","pair_f1","metrics",
                              "cl_point","expand_part","oracle_hap","run_one","one_rep"), envir = environment())
el <- system.time(rr <- parallel::parLapply(cl, jobs, one_rep))[["elapsed"]]
parallel::stopCluster(cl)
res <- do.call(rbind, rr)
write.csv(res, file.path(SD, "s1b_compare.csv"), row.names = FALSE)
sayC("Прогонов ", nrow(res), "; время ", round(el,1), " с")
for (S in c(20L, 40L, 60L)) {
  f <- res[res$S==S & res$level=="full",]; h <- res[res$S==S & res$level=="hap",]
  h <- h[match(f$rep, h$rep),]; d <- h$F1 - f$F1
  sayC("── S=", S, ": F1@0.05 медиана  полное ", round(median(f$F1),4),
       "  коллапс ", round(median(h$F1),4), "; парная Δ медиана ", round(median(d),4))
  sayC("   побед коллапса ", sum(d > 1e-9), "; полного ", sum(d < -1e-9),
       "; ничьих ", sum(abs(d) <= 1e-9), " из ", length(d))
  sayC("   macro ", round(median(f$macro),4), " / ", round(median(h$macro),4),
       "; ARI ", round(median(f$ARI),4), " / ", round(median(h$ARI),4),
       "; точно видов ", round(100*median(f$exact),1), " / ", round(100*median(h$exact),1), " %")
  sayC("   кластеров ", median(f$nclust), " / ", median(h$nclust), " (истина ", S,
       "); смещение ", round(mean(f$nclust-S),2), " / ", round(mean(h$nclust-S),2),
       "; RMSE ", round(sqrt(mean((f$nclust-S)^2)),2), " / ", round(sqrt(mean((h$nclust-S)^2)),2))
  sayC("   lambda_c ", round(median(f$lam_c),1), " / ", round(median(h$lam_c),1),
       "; раздутие x", round(median(f$lam_c)/median(h$lam_c),2),
       "; разрыв скоростей ", round(median(f$rate_gap),1), " / ", round(median(h$rate_gap),1))
  sayC("   порог ", round(median(f$thr),1), " / ", round(median(h$thr),1),
       "; sd порога ", round(median(f$thr_sd),2), " / ", round(median(h$thr_sd),2),
       "; ESS ", round(median(f$ESS_th)), " / ", round(median(h$ESS_th)),
       "; оракул ", round(median(f$oracle),4))
}
writeLines(oC, file.path(SD, "step05j.txt"), useBytes = TRUE)