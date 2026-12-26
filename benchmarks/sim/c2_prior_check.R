setwd("C:/GEN/bGMYC4"); suppressPackageStartupMessages(library(bGMYC4)); library(ape)
for (f in c("c2_likelihoods.R","c2_samplers.R","c2_prior.R"))
  source(file.path("benchmarks/sim", f), encoding = "UTF-8")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }
toy2 <- read.tree(text="(((A:1,B:1):1.5,C:2.5):1.5,(D:3,(E:1.2,F:1.2):1.8):1);")

say("── B. sampler5 под новым приором ──")
Ey <- 3; Ec <- 7; Expy <- 2.5; Expc <- 11
fake <- function(p, d) { if (p[4]<=0||p[5]<=0) return(-Inf)
  Ey*log(p[4]) - p[4]*Expy + Ec*log(p[5]) - p[5]*Expc }
d <- c2_attach(bgmyc.dataprep(toy2))
say("T=", d$.c2T, "; L=", format(d$.c2L,digits=4), "; U=", d$.c2U)
set.seed(20261209)
s5 <- c2_sampler5(d, 200000, 20000, 20, 0,1.5,0,2,2,toy2$Nnode,
                  c(20,20,2,30,30), c(0.75,1,3,1,0.5), fake)
tm <- function(sh,rt,L,U) (sh/rt)*(pgamma(U*rt,sh+1)-pgamma(L*rt,sh+1))/
  (pgamma(U*rt,sh)  -pgamma(L*rt,sh))
for (k in 1:2) {
  sh <- c(Ey,Ec)[k]; rt <- c(Expy,Expc)[k]; x <- s5$lambda[,k]
  es <- mcmcse::ess(x); mcse <- sd(x)/sqrt(es)
  th0 <- sh/rt; th1 <- tm(sh,rt,d$.c2L,d$.c2U)
  say("lambda",k,": mean ",round(mean(x),5),"; теория ",round(th0,5),
      " / усеч. ",round(th1,8),"; z = ",round((mean(x)-th1)/mcse,2),
      "; ESS ",round(es),"; accept ",round(s5$accept[3+k],3))
}

say("\n── C. Детерминированный мини-2x2 (регрессия) ──")
npy <- 60; npc <- 80
pyg <- (seq_len(npy)-.5)*1.5/npy; pcg <- (seq_len(npc)-.5)*2/npc
dc <- c2_attach(bgmyc.dataprep(toy2)); ths <- 2:toy2$Nnode
lse <- function(v) { m <- max(v); m + log(sum(exp(v-m))) }
LL <- list(V1=c(),V3=c(),V4=c())
for (t in ths) { a1<-a3<-a4<-numeric(0)
for (py in pyg) for (pc in pcg) { p <- c(py,pc,t)
a1<-c(a1,c2_v1(p,dc)); a3<-c(a3,c2_v3(p,dc)); a4<-c(a4,c2_v4(p,dc)) }
LL$V1<-c(LL$V1,lse(a1)); LL$V3<-c(LL$V3,lse(a3)); LL$V4<-c(LL$V4,lse(a4)) }
P <- lapply(LL, function(v) exp(v-lse(v)))
for (nm in names(P)) say(nm,": ",paste(round(P[[nm]],5),collapse=" / "),
                         "; argmax t=",ths[which.max(P[[nm]])])

say("\n── D. Новое тождество V4-V3 ──")
worst <- 0
for (pp in list(c(1,1),c(0,0),c(0.5,1.7),c(1.5,0.2))) for (t in ths) {
  p <- c(pp,t); worst <- max(worst, abs((c2_v4(p,dc)-c2_v3(p,dc)) - c2_gap43(p,dc))) }
say("max|V4-V3 - gap43| = ", format(worst, digits=3))
say("Активность усечения (должна быть ~0):")
for (t in ths) { m <- .c2_meta(dc,t,dc$.c2cache); w <- .c2_pow(dc,t,m,1,1)
say("  t=",t," pgamma(L*Expc,Ec)=",format(pgamma(d$.c2L*w$Expc,m$Ec),digits=3),
    " pgamma(U*Expc,Ec)=",format(pgamma(d$.c2U*w$Expc,m$Ec),digits=8)) }
writeLines(out,"benchmarks/notes/c2_prior_check.txt",useBytes=TRUE)