# 2.2d-fix: база Bosmina была вырождена (mrca=NULL -> единичная probmat).
# База = probmat ИЗ СЛЕПКА; сравнения из кэша цепей. Без MCMC. Строки S1a не трогаем.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
BD <- file.path(REPO,"benchmarks","baseline"); BOS <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
stopifnot(requireNamespace("aricode", quietly = TRUE))
LOG <- file.path(SD,"step22d_fix.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.2d-fix старт: ", format(Sys.time()))

cl2lab <- function(cl, labs) { v <- setNames(rep(NA_integer_, length(labs)), labs)
for (i in seq_along(cl)) v[cl[[i]]] <- i
stopifnot(!anyNA(v), length(unique(v)) == length(cl)); v }
vi_ari <- function(a,b) { H <- aricode::entropy(a,b); c(VI=2*H$UV-H$U-H$V, ARI=aricode::ARI(a,b)) }
HARD <- c("py","pc","threshold","logpost"); TAILQ <- c("py","pc","logpost")
gates_of <- function(cv) { rh<-cv$rhat[HARD]; bu<-cv$ess_bulk[HARD]; ta<-cv$ess_tail[TAILQ]
bad <- sum(rh>=1.01,na.rm=TRUE)+sum(bu<400,na.rm=TRUE)+sum(ta<400,na.rm=TRUE)+
  sum(is.na(rh))+sum(is.na(bu))
list(fails=bad, rhat_max=max(rh,na.rm=TRUE), bulk_min=min(bu,na.rm=TRUE)) }
metrics <- function(pl, cv, pm = NULL) {
  tv <- pl$par[,3]; if (is.null(pm)) pm <- spec.probmat(pl)
  labs <- rownames(pm); cl <- suppressWarnings(bgmyc.point(pm, 0.5)); lab <- cl2lab(cl, labs)
  s <- summary(pl); g <- gates_of(cv)
  list(t_mean=mean(tv), t_med=stats::median(tv), t_sd=stats::sd(tv), hpd=hpd_discrete(tv),
       py_mean=mean(pl$par[,1]), pc_mean=mean(pl$par[,2]), pc=s$prior_check,
       lines=length(cl), pm=pm, lab=lab, fails=g$fails,
       rhat_max=g$rhat_max, bulk_min=g$bulk_min) }
cmp <- function(m,b) {
  bl <- b$lab[names(m$lab)]; stopifnot(!anyNA(bl))
  d <- m$pm - b$pm[rownames(m$pm), colnames(m$pm)]
  va <- vi_ari(m$lab, bl); dl <- m$lines - b$lines
  mat <- (abs(dl)>=3) || (va[["VI"]]>=0.15) || (max(abs(d))>=0.05)
  c(dLines=dl, VI=unname(va[["VI"]]), ARI=unname(va[["ARI"]]),
    dPMmax=max(abs(d)), dPMmean=mean(abs(d)), dF1=NA_real_,
    material=mat, tier2=mat || isTRUE(m$fails>0)) }

D <- read.csv(file.path(SD,"s22_prior_grid.csv"), stringsAsFactors = FALSE)
GRID <- expand.grid(py2=c(1.2,1.5,2,3), pc2=c(1.5,2,3), KEEP.OUT.ATTRS = FALSE)
for (tg in c("220","601")) {
  nm <- paste0("MCC_",tg); sn <- readRDS(file.path(BD, paste0("B2_MCC_",tg,".rds")))
  tr <- readRDS(file.path(BOS, if (tg=="220") "mcc_collapsed.rds" else "mcc_full.rds"))
  a <- sn$meta$args
  plb <- structure(list(par=sn$par, accept=sn$summary$accept,
                        priors=c(py1=a$py1,py2=a$py2,pc1=a$pc1,pc2=a$pc2,t1=a$t1,t2=ape::Ntip(tr)-1L),
                        tree=tr, mrca=NULL), class="singlebgmyc")
  say("\n══ ", nm, " ══")
  bad <- spec.probmat(plb)
  say("  причина: probmat при mrca=NULL, max off-diag = ",
      round(max(bad[upper.tri(bad)]), 6), " (0 = единичная)")
  plb2 <- plb; plb2$mrca <- bgmyc.dataprep(tr)$mrca.nodes
  ok <- spec.probmat(plb2)
  say("  с настоящим mrca: max|Δ со слепком| = ",
      format(max(abs(ok - sn$probmat[rownames(ok), colnames(ok)])), digits = 3),
      "; линий = ", length(suppressWarnings(bgmyc.point(ok, 0.5))))
  b <- metrics(plb, sn$conv, pm = sn$probmat)      # база из слепка
  stopifnot(b$lines < ape::Ntip(tr))               # страж против вырождения
  say("  БАЗА: линий ", b$lines, " | t ", round(b$t_mean,2), " | сж py ", b$pc$py$contraction)
  for (i in seq_len(nrow(GRID))) {
    p2 <- GRID$py2[i]; c2 <- GRID$pc2[i]
    isb <- (p2 == 1.5 && c2 == 2); tag <- sprintf("py%.1f_pc%.1f", p2, c2)
    if (isb) m <- b else {
      cf <- file.path(SD,"m22d",paste0("local_",nm,"_",tag,".rds")); stopifnot(file.exists(cf))
      ch <- readRDS(cf); m <- metrics(bgmyc.pool(ch), bgmyc.convergence(ch)) }
    cc <- cmp(m, b)
    ri <- which(D[["dataset"]]==nm & D[["py2"]]==p2 & D[["pc2"]]==c2); stopifnot(length(ri)==1L)
    for (kk in names(cc)) D[[kk]][ri] <- cc[[kk]]
    D[["lines"]][ri]<-m$lines; D[["t_mean"]][ri]<-m$t_mean; D[["t_med"]][ri]<-m$t_med
    D[["t_sd"]][ri]<-m$t_sd; D[["hpd_lo"]][ri]<-m$hpd[1]; D[["hpd_hi"]][ri]<-m$hpd[2]
    D[["py_mean"]][ri]<-m$py_mean; D[["pc_mean"]][ri]<-m$pc_mean
    D[["py_contr"]][ri]<-m$pc$py$contraction; D[["py_absW"]][ri]<-m$pc$py$post_width95
    D[["py_relW"]][ri]<-m$pc$py$rel_width95; D[["pc_contr"]][ri]<-m$pc$pc$contraction
    D[["pc_absW"]][ri]<-m$pc$pc$post_width95
    D[["gate_fails"]][ri]<-m$fails; D[["rhat_max"]][ri]<-m$rhat_max; D[["bulk_min"]][ri]<-m$bulk_min
    say(sprintf("  %s: линий %2d | dLines %+d | VI %.4f | ARI %.4f | dPM %.4f | ворот %d%s",
                tag, m$lines, cc[["dLines"]], cc[["VI"]], cc[["ARI"]], cc[["dPMmax"]], m$fails,
                if (cc[["tier2"]]) "  <-- ЯРУС 2" else "")) } }
write.csv(D, file.path(SD,"s22_prior_grid.csv"), row.names = FALSE)
say("\nCSV обновлён. ГОТОВО: ", format(Sys.time()))