# ══ 2.2e · Ярус 2, тип D: переносится ли приор-чувствительность на пул? ════
# B2_100_hap: 100 деревьев, 220 гаплотипов, 50k/5k/50, seed 42, cores 16.
# База реконструируется из слепка + локальных деревьев; СТРАЖ: probmat identical.
# Линий = n_clusters VI-медианы (point@0.5 на пулах не тождественен медиане).
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
BD <- file.path(REPO,"benchmarks","baseline"); BOS <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
stopifnot(requireNamespace("aricode", quietly = TRUE))
LOG <- file.path(BOS,"step22e_pool.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("2.2e тип D (пул). Старт: ", format(Sys.time()))
cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  all(c(".tip_descendants",".threshold_clusters",".vi") %in% ls(asNamespace("bGMYC4"), all.names=TRUE)) })
parallel::stopCluster(cl0); stopifnot(isTRUE(okw[[1]])); say("Воркер: OK")

ball_r <- function(vi, w, level=0.95) { o <- order(vi); cw <- cumsum(w[o])
k <- which(cw >= level)[1L]; if (is.na(k)) k <- length(o); vi[o][k] }
vi_ari <- function(a,b) { H <- aricode::entropy(a,b); c(VI=2*H$UV-H$U-H$V, ARI=aricode::ARI(a,b)) }
summ_pool <- function(res) {
  th <- unlist(lapply(res, function(r) r$par[,3]), use.names=FALSE)
  pm <- spec.probmat(res); p <- bgmyc.partitions(res); m <- bgmyc.median(p)
  list(pm=pm, part=m$partition, lines=m$n_clusters, prob=m$probability,
       evi=m$expected_vi, r95=ball_r(m$vi, p$weights), U=p$n_unique,
       cand=m$candidates, exact=m$exact, t_mean=mean(th), t_med=stats::median(th),
       hpd=hpd_discrete(th), n=length(th)) }

sn <- readRDS(file.path(BD,"B2_100_hap.rds")); a <- sn$meta$args
trs <- readRDS(file.path(BOS,"trees_collapsed_800.rds"))
idx <- sn$meta$idx100; stopifnot(length(idx)==sn$meta$n_trees)
trees <- trs[idx]; nt <- length(trees)
pri <- c(py1=a$py1, py2=a$py2, pc1=a$pc1, pc2=a$pc2, t1=a$t1, t2=ape::Ntip(trees[[1]])-1L)
res_b <- lapply(seq_len(nt), function(i) {
  tr <- trees[[i]]
  structure(list(par=sn$par[[i]],
                 accept=as.numeric(sn$summary$per_tree[i, c("acc_py","acc_pc","acc_th")]),
                 tree=tr, mrca=bgmyc.dataprep(tr)$mrca.nodes, priors=pri), class="singlebgmyc") })
class(res_b) <- "multibgmyc"
pm_chk <- spec.probmat(res_b)
dmax <- max(abs(pm_chk - sn$probmat[rownames(pm_chk), colnames(pm_chk)]))
say("СТРАЖ базы: max|probmat - слепок| = ", format(dmax, digits=3),
    "; identical = ", identical(pm_chk, sn$probmat))
stopifnot(dmax == 0)
b <- summ_pool(res_b)
say(sprintf("БАЗА: линий %d | U %d | кандидатов %d%s | mean t %.3f | HPD [%d,%d] | expected VI %.4f | r95 %.4f | вес медианы %.6f",
            b$lines, b$U, b$cand, if (b$exact) " (exact)" else " (top-K)", b$t_mean,
            b$hpd[1], b$hpd[2], b$evi, b$r95, b$prob))
stopifnot(b$lines == 36, b$U == 3091)   # якоря 2.1g
say("Якоря 2.1g сошлись (36 линий, U=3091)")

rows <- list(); k <- 0L; t0 <- Sys.time()
for (p2 in c(1.2, 2.0)) {
  tag <- sprintf("py%.1f", p2)
  cf <- file.path(SD,"m22e", paste0("local_B2_100_hap_", tag, ".rds"))
  dir.create(file.path(SD,"m22e"), showWarnings=FALSE)
  res <- if (file.exists(cf)) tryCatch(readRDS(cf), error=function(e) NULL) else NULL
  src <- "кэш"
  if (is.null(res)) {
    res <- suppressMessages(suppressWarnings(bgmyc.multiphylo(trees, mcmc=a$mcmc,
                                                              burnin=a$burnin, thinning=a$thinning, py1=0, py2=p2, pc1=0, pc2=a$pc2,
                                                              t1=a$t1, t2=a$t2, scale=sn$meta$scale, start=a$start, cores=16L, seed=a$seed)))
    saveRDS(res, cf); src <- "новая" }
  m <- summ_pool(res)
  bl <- b$part[names(m$part)]; stopifnot(!anyNA(bl))
  va <- vi_ari(m$part, bl); d <- m$pm - b$pm[rownames(m$pm), colnames(m$pm)]
  dl <- m$lines - b$lines
  mat <- (abs(dl)>=3) || (va[["VI"]]>=0.15) || (max(abs(d))>=0.05)
  k <- k+1L
  rows[[k]] <- data.frame(py2=p2, pc2=a$pc2, source=src, lines=m$lines, base_lines=b$lines,
                          dLines=dl, VI=unname(va[["VI"]]), ARI=unname(va[["ARI"]]), dPMmax=max(abs(d)),
                          dPMmean=mean(abs(d)), t_mean=m$t_mean, base_t_mean=b$t_mean, hpd_lo=m$hpd[1],
                          hpd_hi=m$hpd[2], U=m$U, base_U=b$U, evi=m$evi, base_evi=b$evi, r95=m$r95,
                          base_r95=b$r95, prob_median=m$prob, material=mat, stringsAsFactors=FALSE)
  write.csv(do.call(rbind, rows), file.path(BOS,"s22e_tier2_pool.csv"), row.names=FALSE)
  say(sprintf("%s [%s]: линий %d (%+d) | VI %.4f | ARI %.4f | dPM %.4f | mean t %.3f | HPD [%d,%d] | U %d | expVI %.4f | r95 %.4f%s",
              tag, src, m$lines, dl, va[["VI"]], va[["ARI"]], max(abs(d)), m$t_mean,
              m$hpd[1], m$hpd[2], m$U, m$evi, m$r95,
              if (mat) "  <-- МАТЕРИАЛЬНО: переносится на пул" else "  <-- не материально на пуле")) }
say("Время: ", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), " мин")
say("ГОТОВО: ", format(Sys.time()))