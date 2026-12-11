## ══ 2.0c-iii РЕВИЗИЯ 2 · V1 / V2 / V2wide × 2 старта ══════════════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ.
## ОБЪЯВЛЕНО ДО ПРОГОНА (по результату не подгоняется):
##   6 фикстур Kingman: S=20/40/60 × r=1,2; mcmc 50000/5000/50
##   V1 = ожидательное + Moran (= пакет); V2 = ожидательное + свободные lambda;
##   V2wide = V2 с границами приора в 100 раз шире (чувствительность)
##   Приор lambda: лог-равномерный [1e-8/T, 1e8/T]; V2wide — [1e-10/T, 1e10/T]
##   Мультистарт: t0 ∈ {round(Nnode/2), round(Nnode/10)} — от дерева, не от истины
##   Ворота: медианное r95(V2)/r95(V1) >= 1.10. Если r95(V1)=0, а r95(V2)>0 —
##     ворота пройдены по этой фикстуре; оба нуля — фикстура исключается с записью
##   ESS(t) < 400 или расхождение стартов -> флаг, не тихая правка
##   V3/V4 исключены (III.6); их вырожденность проверяется детерминированно
## =============================================================================
## 2.0c-L (09.12.2026) ОБЪЯВЛЕНО ДО ПРОГОНА:
##   m=200000 (burnin 20000, thinning 50 -> 3600 выборок); seed/scale/приоры/старты те же
##   К1: ESS_t >= 400 на всех 36 цепях — флаг 50k снят
##   К2: удлинение — строгое продолжение: par200k[1:600,] identical par50k[301:900,]
##   К3: ворота пересчитываются по тому же правилу; ожидаем медиану 1.00 (отрицательный)
##   Если ESS_t < 400 остаётся — молча не удлиняем, записываем и адресуем 2.1
##   Если r95 изменился — фиксируем новый факт, не подгоняем
## ═════════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
ND <- file.path(REPO,"benchmarks","notes"); setwd(REPO)
dir.create(ND, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
options(warnPartialMatchDollar = TRUE)
for (f in c("c2_likelihoods.R","c2_samplers.R","c2_prior.R"))
  source(file.path(SD,f), encoding="UTF-8")
source(file.path(SD,"simulate_k.R"), encoding="UTF-8")
M_RUN <- 200000L   # 2.0c-L: удлинение 50k->200k; базовый дизайн 50000L
pair_f1 <- function(a,b){ tb <- table(a,b)
tp <- sum(choose(tb,2)); pa <- sum(choose(rowSums(tb),2)); pb <- sum(choose(colSums(tb),2))
if (pa==0||pb==0) return(NA_real_); pr <- tp/pb; rc <- tp/pa
if (pr+rc==0) 0 else 2*pr*rc/(pr+rc) }
macro_f1 <- function(tv,est){ tb <- table(tv,est)
mean(vapply(seq_len(nrow(tb)), function(r){ cc <- which.max(tb[r,])
pr <- tb[r,cc]/sum(tb[,cc]); rc <- tb[r,cc]/sum(tb[r,])
if (pr+rc==0) 0 else 2*pr*rc/(pr+rc) }, numeric(1))) }
essf <- function(x){ if (!requireNamespace("mcmcse",quietly=TRUE)) return(as.numeric(length(x)))
  e <- tryCatch(as.numeric(mcmcse::ess(x)), error=function(e) NA_real_)
  if (length(e)!=1L||!is.finite(e)) NA_real_ else e }
scal <- function(x) if (length(x)==1L && is.finite(as.numeric(x))) as.numeric(x) else NA_real_
mx <- function(x){ x <- x[is.finite(x)]; if (length(x)) max(x) else NA_real_ }
mn <- function(x){ x <- x[is.finite(x)]; if (length(x)) min(x) else NA_real_ }
LOG <- file.path(ND,"c2_run.txt"); out <- character(0)
say <- function(...){ s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")))
say("Старт: ", format(Sys.time()))

tree_ok <- function(tr){ n <- ape::Ntip(tr); term <- tr$edge.length[tr$edge[,2] <= n]
all(is.finite(tr$edge.length)) && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
  length(term)==n && all(term > 0) }
make_fixture <- function(S,r){ for (k in 0:10){
  s <- sim_s1k(S, N=601L, seed=3000L*S + r + 100000L*k)
  if (tree_ok(s$tree)) return(s) }; stop("нет фикстуры S=",S," r=",r) }
run3 <- function(d, sc, seed, lik, m=50000, st){ set.seed(seed)
  c2_sampler3(d, m, m%/%10, if (m>=50000) 50 else 10, 0,1.5,0,2,2, d$tree$Nnode, sc, st, lik) }
tune <- function(tr, sc0, seed){ sc <- sc0; sgn <- c(-1,-1,1); prev <- NULL
d <- c2_attach(bgmyc.dataprep(tr), decades=8)
st <- c2_start(tr,0,1.5,0,2,2,tr$Nnode)
for (i in 1:6){ a <- run3(d, sc, seed, c2_v1, 3000, st)$accept
if (!is.null(prev)) for (k in 1:3) if (abs(a[k]-.30) > abs(prev[k]-.30)) sgn[k] <- -sgn[k]
prev <- a; sc <- pmax(0.05, sc*exp(sgn*2*(a-.30))) }
list(scale=sc, accept=a) }

SETUP <- file.path(SD,"c2_setup.rds")
if (file.exists(SETUP)) { z <- readRDS(SETUP); SC <- z$SC; FIX <- z$FIX
say("Настройка из кэша: ", SETUP)
} else {
  tc <- read.csv(file.path(SD,"tune_s1a.csv")); SC <- list()
  for (S in c(20L,40L,60L)){ f1 <- make_fixture(S,1L)
  sc0 <- as.numeric(tc[tc$S==S, c("scale1","scale2","scale3")])
  zz <- tune(f1$tree, sc0, 4000L*S+1L); SC[[as.character(S)]] <- zz$scale
  say("Настройка S=",S,": scale ",paste(round(zz$scale,3),collapse="/"),
      "; accept ",paste(round(zz$accept,3),collapse="/")) }
  FIX <- list(); i <- 0L
  for (S in c(20L,40L,60L)) for (r in 1:2){ i <- i+1L; f <- make_fixture(S,r)
  FIX[[i]] <- list(S=S, r=r, tree=f$tree, truth=f$truth,
                   min_spec=f$diag$min_spec, sc=SC[[as.character(S)]]) }
  saveRDS(list(SC=SC, FIX=FIX), SETUP)
}
say("Фикстур: ", length(FIX))

## ── ЧАСТЬ A: детерминированный профиль + связи (без MCMC) ───────────────────
say("\n── A. Детерминированный профиль (py=0.75) и связи времён ──")
pcs <- c(0, 0.5, 1, 1.5, 2); profA <- list()
for (fi in seq_along(FIX)) {
  tr <- FIX[[fi]]$tree; NN <- tr$Nnode; NT <- ape::Ntip(tr)
  d <- c2_attach(bgmyc.dataprep(tr), decades=8)
  ncl <- vapply(2:NN, function(t) NT - .c2_meta(d,t,d$.c2cache)$Ec, numeric(1))
  say("S=",FIX[[fi]]$S," r=",FIX[[fi]]$r,": порогов ",length(ncl),
      "; различных разбиений ",length(unique(ncl)),
      "; макс кластеров ",max(ncl)," (Nnode=",NN,"); порогов на максимуме ",
      sum(ncl==max(ncl)), sep="")
  M <- matrix(NA_real_, length(pcs), 6,
              dimnames=list(as.character(pcs), c("tV1","tV3","tV4","hV1","hV3","hV4")))
  for (j in seq_along(pcs)) {
    v <- t(vapply(2:NN, function(t){ p <- c(0.75, pcs[j], t)
    c(c2_v1(p,d), c2_v3(p,d), c2_v4(p,d)) }, numeric(3)))
    M[j,] <- c(which.max(v[,1])+1, which.max(v[,2])+1, which.max(v[,3])+1,
               max(v[,1]), max(v[,2]), max(v[,3]))
  }
  profA[[fi]] <- M
  b1 <- which.max(M[,"hV1"]); b3 <- which.max(M[,"hV3"])
  say("   V1 argmax: pc=",pcs[b1]," t=",M[b1,"tV1"],
      "; V3 argmax: pc=",pcs[b3]," t=",M[b3,"tV3"],
      "; V3 глобальный макс минус макс при pc=1: ", round(M[b3,"hV3"] - M[3,"hV3"], 1), sep="")
}
saveRDS(profA, file.path(SD,"c2_profileA.rds"))

## ── ЧАСТЬ B: MCMC ───────────────────────────────────────────────────────────
one_job <- function(job) {
  z <- data.frame(S=job$S, r=job$r, variant=job$variant, start=job$start,
                  ok=FALSE, err="", t_mean=NA_real_, t_med=NA_real_, t_sd=NA_real_,
                  t_lo=NA_real_, t_hi=NA_real_, py_med=NA_real_, pc_med=NA_real_,
                  lc_med=NA_real_, lc_true=2/job$min_spec, ess_t=NA_real_, ess_pc=NA_real_,
                  acc1=NA_real_, acc2=NA_real_, acc3=NA_real_, acc4=NA_real_, acc5=NA_real_,
                  nclust=NA_integer_, n_unique=NA_integer_, exp_vi=NA_real_, med_exact=NA,
                  r50=NA_real_, r90=NA_real_, r95=NA_real_, mass95=NA_real_,
                  lo95=NA_integer_, hi95=NA_integer_, vi_truth=NA_real_, F1=NA_real_,
                  macro=NA_real_, ARI=NA_real_, bias=NA_integer_,
                  trunc_lo=NA_real_, trunc_hi=NA_real_, secs=NA_real_, stringsAsFactors=FALSE)
  step <- "template"
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    tr <- job$tree; tv <- job$truth[tr$tip.label]; NN <- tr$Nnode
    wide <- job$variant == "V2wide"
    MM <- if (is.null(job[["m"]])) 50000L else as.integer(job[["m"]])
    stopifnot(MM >= 1L)
    BI <- MM %/% 10L; TH <- if (MM >= 50000L) 50L else 10L
    step <- "dataprep";  dp <- bgmyc.dataprep(tr)
    step <- "attach";    d  <- c2_attach(dp, decades = if (wide) 10 else 8)
    step <- "start";     st <- c2_start(tr,0,1.5,0,2,2,NN); st[3] <- job$start
    seed <- 4000L*job$S + job$r
    if (job$variant %in% c("V2","V2wide")) {
      step <- "moran0"; m0 <- .c2_meta(d, st[3], d$.c2cache)
      w0 <- .c2_pow(d, st[3], m0, st[1], st[2])
      st5 <- c(st, m0$Ey/w0$Expy, m0$Ec/w0$Expc)
      st5[4:5] <- pmin(pmax(st5[4:5], d$.c2L*1.001), d$.c2U*0.999)
      step <- "sampler5"; set.seed(seed)
      res <- c2_sampler5(d, MM, BI, TH, 0,1.5,0,2,2,NN, c(job$sc,30,30), st5, c2_v2)
      step <- "lambda"; z$lc_med <- median(res$lambda[,2])
      z$acc4 <- res$accept[4]; z$acc5 <- res$accept[5]
    } else { step <- "sampler3"; res <- run3(d, job$sc, seed, c2_v1, MM, st) }
    step <- "par"; P <- res$par
    z$t_mean <- mean(P[,3]); z$t_med <- median(P[,3]); z$t_sd <- sd(P[,3])
    step <- "quantile"; q <- quantile(P[,3], c(.025,.975)); z$t_lo <- q[1]; z$t_hi <- q[2]
    z$py_med <- median(P[,1]); z$pc_med <- median(P[,2])
    step <- "ess"; z$ess_t <- essf(P[,3]); z$ess_pc <- essf(P[,2])
    z$acc1 <- res$accept[1]; z$acc2 <- res$accept[2]; z$acc3 <- res$accept[3]
    step <- "partitions"; p <- bgmyc.partitions(res)
    step <- "median";     m <- bgmyc.median(p)
    step <- "est";        est <- m$partition[names(tv)]
    z$nclust <- as.integer(m$n_clusters); z$n_unique <- as.integer(p$n_unique)
    z$exp_vi <- scal(m$expected_vi); z$med_exact <- isTRUE(m$exact)
    step <- "ball50"; z$r50 <- scal(bgmyc.ball(p,m,0.50)$radius)
    step <- "ball90"; z$r90 <- scal(bgmyc.ball(p,m,0.90)$radius)
    step <- "ball95"; b95 <- bgmyc.ball(p,m,0.95)
    z$r95 <- scal(b95$radius); z$mass95 <- scal(b95$mass)
    step <- "range"
    if (length(b95$nclust_range) >= 2L) { z$lo95 <- as.integer(b95$nclust_range[1])
    z$hi95 <- as.integer(b95$nclust_range[2]) }
    step <- "vi";   z$vi_truth <- scal(bGMYC4:::.vi(tv, est))
    step <- "f1";   z$F1 <- scal(pair_f1(tv,est))
    step <- "macro";z$macro <- scal(macro_f1(tv,est))
    step <- "ari"
    z$ARI <- if (requireNamespace("aricode",quietly=TRUE))
      scal(aricode::ARI(as.integer(factor(tv)), as.integer(factor(est)))) else NA_real_
    step <- "bias"; z$bias <- as.integer(m$n_clusters - length(unique(tv)))
    step <- "guard"; tl <- 0; th <- 1
    for (i in seq_len(nrow(P))) {
      mm <- .c2_meta(d, P[i,3], d$.c2cache); ww <- .c2_pow(d, P[i,3], mm, P[i,1], P[i,2])
      tl <- max(tl, pgamma(d$.c2L*ww$Expc, mm$Ec), pgamma(d$.c2L*ww$Expy, mm$Ey))
      th <- min(th, pgamma(d$.c2U*ww$Expc, mm$Ec), pgamma(d$.c2U*ww$Expy, mm$Ey)) }
    z$trunc_lo <- tl; z$trunc_hi <- th
    step <- "saveRDS"
    saveRDS(P, file.path(SD, sprintf("c2_par_S%d_r%d_%s_t%d.rds",
                                     job$S, job$r, job$variant, job$start)))
    step <- "done"; z$secs <- proc.time()[["elapsed"]] - t0; z$ok <- TRUE
  }, error=function(e){ z$err <<- paste0("[", step, "] ", conditionMessage(e)) })
  z
}
bind_rows_safe <- function(lst){ nms <- unique(unlist(lapply(lst,names)))
do.call(rbind, lapply(lst, function(d){
  for (nm in setdiff(nms,names(d))) d[[nm]] <- NA; d[,nms,drop=FALSE] })) }

preflight <- function(){ cl <- parallel::makeCluster(1L)
on.exit(try(parallel::stopCluster(cl), silent=TRUE), add=TRUE)
parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(bGMYC4))
  SDw <- "C:/GEN/bGMYC4/benchmarks/sim"
  for (f in c("c2_likelihoods.R","c2_samplers.R","c2_prior.R"))
    source(file.path(SDw,f), encoding="UTF-8")
  c(ver=as.character(packageVersion("bGMYC4")),
    ball=exists("bgmyc.ball",mode="function"), median=exists("bgmyc.median",mode="function"),
    partitions=exists("bgmyc.partitions",mode="function"),
    sampler5=exists("c2_sampler5",mode="function")) })[[1]] }
pf <- preflight(); say("Пре-флайт: ", paste(names(pf), pf, collapse="; "))
stopifnot(all(pf[c("ball","median","partitions","sampler5")] == "TRUE"))

VARS <- c("V1","V2","V2wide")
starts_of <- function(NN) c(round(NN/2), round(NN/10))
say("Дымовой тест (m=3000)...")
smoke <- bind_rows_safe(lapply(VARS, function(v)
  one_job(c(FIX[[1]], list(variant=v, start=starts_of(FIX[[1]]$tree$Nnode)[1], m=3000L)))))
for (i in seq_len(nrow(smoke))) say("  ",smoke$variant[i],": ok=",smoke$ok[i],
                                    if (smoke$ok[i]) paste0("; t_med=",smoke$t_med[i],"; r95=",round(smoke$r95[i],4))
                                    else paste0("; ОШИБКА: ",smoke$err[i]))
if (any(!smoke$ok)) stop("Дымовой тест провален.")

jobs <- list(); i <- 0L
for (f in FIX) for (v in VARS) for (s in starts_of(f$tree$Nnode)) {
  i <- i+1L; jobs[[i]] <- c(f, list(variant=v, start=s, m=M_RUN)) }
say("Цепей: ", length(jobs))

run_parallel <- function(jobs, ncores=16L, chunk=18L){
  cl <- parallel::makeCluster(ncores)
  on.exit(try(parallel::stopCluster(cl), silent=TRUE), add=TRUE)
  parallel::clusterEvalQ(cl, { suppressPackageStartupMessages({library(bGMYC4);library(ape)}); NULL })
  parallel::clusterEvalQ(cl, { SDw <- "C:/GEN/bGMYC4/benchmarks/sim"
  for (f in c("c2_likelihoods.R","c2_samplers.R","c2_prior.R"))
    source(file.path(SDw,f), encoding="UTF-8"); NULL })
  parallel::clusterExport(cl, c("one_job","run3","pair_f1","macro_f1","essf","scal",
                                "bind_rows_safe","SD","REPO"), envir=globalenv())
  ch <- split(seq_along(jobs), ceiling(seq_along(jobs)/chunk)); ra <- list(); t0 <- Sys.time()
  for (ci in seq_along(ch)) {
    ra[[ci]] <- bind_rows_safe(parallel::parLapplyLB(cl, jobs[ch[[ci]]], one_job))
    d0 <- bind_rows_safe(ra)
    write.csv(d0, file.path(SD,"c2_run.csv"), row.names=FALSE)
    say("Чанк ",ci,"/",length(ch),": готово ",nrow(d0),"; ошибок ",sum(!d0$ok),
        "; прошло ",round(as.numeric(difftime(Sys.time(),t0,units="mins")),1)," мин")
    bad <- d0[!d0$ok, c("S","r","variant","start","err"), drop=FALSE]
    if (nrow(bad)) for (i in seq_len(nrow(bad)))
      say("  ОШИБКА S=",bad$S[i]," r=",bad$r[i]," ",bad$variant[i]," t0=",bad$start[i],": ",bad$err[i])
  }
  bind_rows_safe(ra) }
df <- run_parallel(jobs, ncores=16L, chunk=36L)
write.csv(df, file.path(SD,"c2_run.csv"), row.names=FALSE)

say("\n── Итоги (медианы по фикстурам, старт 1) ──")
s1 <- starts_of(FIX[[1]]$tree$Nnode)[1]
for (v in VARS) { s <- df[df$variant==v & df$ok & df$start==s1, ]
if (!nrow(s)) { say(v,": нет данных"); next }
say(v,": t_med ",round(median(s$t_med),2),"; t_sd ",round(median(s$t_sd),3),
    "; r95 ",round(median(s$r95),4),"; линий ",round(median(s$nclust),1),
    "; F1 ",round(median(s$F1),4),"; bias ",round(median(s$bias),1),
    "; ESS_t ",round(median(s$ess_t)),"; pc ",round(median(s$pc_med),3)) }

say("\n── ВОРОТА: r95(V2)/r95(V1), парно ──")
b <- df[df$variant=="V1" & df$ok & df$start==s1, c("S","r","r95")]; names(b)[3] <- "rV1"
gate <- FALSE
for (v in c("V2","V2wide")) {
  s <- df[df$variant==v & df$ok & df$start==s1, c("S","r","r95")]
  if (!nrow(s)) next
  mg <- merge(s,b,by=c("S","r")); use <- !(mg$rV1==0 & mg$r95==0)
  rat <- ifelse(mg$rV1[use]==0, Inf, mg$r95[use]/mg$rV1[use])
  md <- median(rat[is.finite(rat)]); pass <- any(mg$rV1==0 & mg$r95>0) || (is.finite(md) && md>=1.10)
  gate <- gate || pass
  say(v,": медиана отношения ",round(md,4),"; нулевых V1 ",sum(mg$rV1==0),
      "; исключено ",sum(!use)," ",if (pass) "ПРОХОДИТ" else "не проходит") }
say("РЕШЕНИЕ: ", if (gate) "идём к 150 репликам" else "отрицательный результат, фиксируем")

say("\n── Согласие стартов и стражи ──")
for (v in VARS) { s <- df[df$variant==v & df$ok, c("S","r","start","t_med","r95")]
if (!nrow(s)) next
a <- s[s$start==s1,]; bb <- s[s$start!=s1,]
mg <- merge(a,bb,by=c("S","r"),suffixes=c("_a","_b"))
say(v,": медиана |Δt_med| ",round(median(abs(mg$t_med_a-mg$t_med_b)),3),
    "; max |Δt_med| ",round(mx(abs(mg$t_med_a-mg$t_med_b)),3)) }
say("max trunc_lo ",format(mx(df$trunc_lo),digits=3),
    "; min trunc_hi ",format(mn(df$trunc_hi),digits=8))
say("Цепей с t_sd==0: ",sum(df$t_sd==0,na.rm=TRUE),"; ESS_t<400: ",sum(df$ess_t<400,na.rm=TRUE))
say("Готово: ",format(Sys.time()))