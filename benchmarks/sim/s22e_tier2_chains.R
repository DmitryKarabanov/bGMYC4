# ══ 2.2e · Ярус 2, цепные ячейки (типы A/B/B'/C) ══════════════════════════
# 200k x 4, burnin 5000, thinning 50, dispersed, seed 42. База ТОЖЕ на 200k
# (согласование по длине). Ворота: Rhat<1.01, bulk>=400, tail>=400 (py/pc/logpost).
# Материальность: |dLines|>=3 | VI>=0.15 | max|dPM|>=0.05 | dF1<=-0.02.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
BD <- file.path(REPO,"benchmarks","baseline"); BOS <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
stopifnot(requireNamespace("aricode", quietly = TRUE))
source(file.path(SD,"simulate.R"), encoding = "UTF-8")
LOG <- file.path(SD,"step22e_chains.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.2e цепные ячейки. Старт: ", format(Sys.time()), " | пакет ", as.character(packageVersion("bGMYC4")))
cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  all(c(".ess_bulk",".rhat",".chain_quantities") %in% ls(asNamespace("bGMYC4"), all.names=TRUE)) })
parallel::stopCluster(cl0); stopifnot(isTRUE(okw[[1]])); say("Воркер: OK")

MM <- 200000L; BU <- 5000L; TH <- 50L
dir.create(file.path(SD,"m22e"), showWarnings = FALSE)
tune <- read.csv(file.path(SD,"tune_s1a.csv"))
HARD <- c("py","pc","threshold","logpost"); TAILQ <- c("py","pc","logpost")

cl2lab <- function(cl, labs) { v <- setNames(rep(NA_integer_, length(labs)), labs)
for (i in seq_along(cl)) v[cl[[i]]] <- i
stopifnot(!anyNA(v), length(unique(v)) == length(cl)); v }
vi_ari <- function(a,b) { H <- aricode::entropy(a,b); c(VI=2*H$UV-H$U-H$V, ARI=aricode::ARI(a,b)) }
pair_f1 <- function(truth, pred) {
  tb <- as.numeric(table(truth)); pb <- as.numeric(table(pred))
  bo <- as.numeric(table(paste(truth, pred, sep="\r")))
  tp <- sum(choose(bo,2)); pp <- sum(choose(pb,2)); ap <- sum(choose(tb,2))
  if (pp==0 || ap==0) return(NA_real_); pr <- tp/pp; rc <- tp/ap
  if (pr+rc==0) return(0); 2*pr*rc/(pr+rc) }
gates_of <- function(cv) { rh <- cv$rhat[HARD]; bu <- cv$ess_bulk[HARD]; ta <- cv$ess_tail[TAILQ]
bad <- sum(rh>=1.01,na.rm=TRUE)+sum(bu<400,na.rm=TRUE)+sum(ta<400,na.rm=TRUE)+
  sum(is.na(rh))+sum(is.na(bu))
list(fails=bad, rhat_max=max(rh,na.rm=TRUE), bulk_min=min(bu,na.rm=TRUE),
     tail_min=min(ta,na.rm=TRUE)) }
metrics <- function(ch, truth=NULL) {
  pl <- bgmyc.pool(ch); cv <- bgmyc.convergence(ch); tv <- pl$par[,3]
  pm <- spec.probmat(pl); labs <- rownames(pm)
  cl <- suppressWarnings(bgmyc.point(pm, 0.5)); lab <- cl2lab(cl, labs)
  s <- summary(pl); g <- gates_of(cv)
  perchain <- t(vapply(ch$chains, function(r) c(t_mean=mean(r$par[,3]),
                                                t_med=stats::median(r$par[,3]), py_mean=mean(r$par[,1]), acc_t=r$accept[3]), numeric(4)))
  list(t_mean=mean(tv), t_med=stats::median(tv), t_sd=stats::sd(tv), hpd=hpd_discrete(tv),
       py_mean=mean(pl$par[,1]), pc=s$prior_check, lines=length(cl), pm=pm, lab=lab,
       F1=if (is.null(truth)) NA_real_ else pair_f1(truth[labs], lab),
       fails=g$fails, rhat_max=g$rhat_max, bulk_min=g$bulk_min, tail_min=g$tail_min,
       perchain=perchain, n_samp=nrow(pl$par)) }
cmp <- function(m,b) { bl <- b$lab[names(m$lab)]; stopifnot(!anyNA(bl))
d <- m$pm - b$pm[rownames(m$pm), colnames(m$pm)]; va <- vi_ari(m$lab, bl)
dl <- m$lines-b$lines; df <- m$F1-b$F1
mat <- (abs(dl)>=3) || (va[["VI"]]>=0.15) || (max(abs(d))>=0.05) || (!is.na(df) && df<=-0.02)
c(dLines=dl, VI=unname(va[["VI"]]), ARI=unname(va[["ARI"]]), dPMmax=max(abs(d)),
  dPMmean=mean(abs(d)), dF1=df, material=mat, tier2=mat || isTRUE(m$fails>0)) }

DS <- list()
for (S in c(20L,40L,60L)) for (r in 1:2) {
  nm <- sprintf("S%d_r%d", S, r); s <- sim_s1a(S, seed=1000L*S+r)
  DS[[nm]] <- list(tree=s$tree, truth=s$truth,
                   scale=as.numeric(tune[tune[["S"]]==S, c("scale1","scale2","scale3")]), local=FALSE) }
for (tg in c("220","601")) { nm <- paste0("MCC_",tg)
sn <- readRDS(file.path(BD, paste0("B2_MCC_",tg,".rds")))
tr <- readRDS(file.path(BOS, if (tg=="220") "mcc_collapsed.rds" else "mcc_full.rds"))
DS[[nm]] <- list(tree=tr, truth=NULL, scale=sn$meta$scale, local=TRUE) }

FLAG <- data.frame(
  ds   = c("S20_r1","MCC_601","MCC_220","MCC_220","S40_r1","S40_r1","S60_r1","S60_r1"),
  py2  = c(3, 3, 1.2, 2, 1.2, 2, 2, 2),
  pc2  = c(2, 2, 2, 2, 2, 2, 1.5, 2),
  type = c("A","A","B","B","Bp","Bp","C","C"), stringsAsFactors = FALSE)

run_cell <- function(d, nm, p2, c2) {
  tag <- sprintf("py%.1f_pc%.1f", p2, c2)
  cf <- file.path(SD,"m22e", paste0(if (d$local) "local_" else "", nm,"_",tag,".rds"))
  ch <- if (file.exists(cf)) tryCatch(readRDS(cf), error=function(e) NULL) else NULL
  src <- "кэш"
  if (is.null(ch)) {
    ch <- suppressMessages(suppressWarnings(bgmyc.chains(d$tree, mcmc=MM, burnin=BU,
                                                         thinning=TH, py1=0, py2=p2, pc1=0, pc2=c2, t1=2, t2=NULL, scale=d$scale,
                                                         start=NULL, nchains=4L, seed=42, cores=4L, dispersed=TRUE)))
    saveRDS(ch, cf); src <- "новая" }
  list(m = metrics(ch, d$truth), src = src, tag = tag) }

rows <- list(); k <- 0L; t0 <- Sys.time()
for (nm in unique(FLAG$ds)) {
  d <- DS[[nm]]; say("\n══ ", nm, " (типсов ", ape::Ntip(d$tree), ") ══")
  bb <- run_cell(d, nm, 1.5, 2); b <- bb$m
  say(sprintf("  база 200k [%s]: линий %d | t %.2f | F1 %s | ворот %d | выборок %d",
              bb$src, b$lines, b$t_mean, ifelse(is.na(b$F1),"—",sprintf("%.4f",b$F1)), b$fails, b$n_samp))
  say("  по-цепно (t_mean): ", paste(round(b$perchain[,"t_mean"],2), collapse=" / "))
  fl <- FLAG[FLAG$ds == nm, ]
  for (i in seq_len(nrow(fl))) {
    rr <- run_cell(d, nm, fl$py2[i], fl$pc2[i]); m <- rr$m; cc <- cmp(m, b); k <- k+1L
    rows[[k]] <- data.frame(dataset=nm, type=fl$type[i], py2=fl$py2[i], pc2=fl$pc2[i],
                            source=rr$src, n_samp=m$n_samp, lines=m$lines, base_lines=b$lines,
                            t_mean=m$t_mean, t_med=m$t_med, t_sd=m$t_sd, hpd_lo=m$hpd[1], hpd_hi=m$hpd[2],
                            py_mean=m$py_mean, py_contr=m$pc$py$contraction, py_absW=m$pc$py$post_width95,
                            py_relW=m$pc$py$rel_width95, F1=m$F1, base_F1=b$F1,
                            gate_fails=m$fails, rhat_max=m$rhat_max, bulk_min=m$bulk_min, tail_min=m$tail_min,
                            dLines=cc[["dLines"]], VI=cc[["VI"]], ARI=cc[["ARI"]], dPMmax=cc[["dPMmax"]],
                            dPMmean=cc[["dPMmean"]], dF1=cc[["dF1"]], material=cc[["material"]],
                            still_tier2=cc[["tier2"]], stringsAsFactors=FALSE)
    write.csv(do.call(rbind, rows), file.path(SD,"s22e_tier2_chains.csv"), row.names=FALSE)
    say(sprintf("  %s тип %s [%s]: линий %d | t %.2f | ворот %d (Rhat %.4f bulk %.0f tail %.0f) | dLines %+d VI %.4f dPM %.4f%s",
                rr$tag, fl$type[i], rr$src, m$lines, m$t_mean, m$fails, m$rhat_max, m$bulk_min,
                m$tail_min, cc[["dLines"]], cc[["VI"]], cc[["dPMmax"]],
                if (cc[["material"]]) "  <-- МАТЕРИАЛЬНО на 200k" else "  <-- снято на 200k"))
    say("    по-цепно t_mean: ", paste(round(m$perchain[,"t_mean"],2), collapse=" / "),
        " | acc_t: ", paste(round(m$perchain[,"acc_t"],3), collapse=" / ")) } }
say("\n══ ИТОГ ══")
D <- do.call(rbind, rows)
for (tp in unique(D$type)) { z <- D[D$type==tp, ]
say("тип ", tp, ": материальных на 200k ", sum(z$material>0), "/", nrow(z),
    "; провалов ворот ", sum(z$gate_fails>0)) }
say("Время: ", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), " мин")
say("ГОТОВО: ", format(Sys.time()))