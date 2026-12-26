REPO <- "C:/GEN/bGMYC4"; setwd(REPO)
suppressPackageStartupMessages(library(bGMYC4)); library(ape)
source("benchmarks/sim/c2_likelihoods.R", encoding = "UTF-8")
source("benchmarks/sim/c2_samplers.R",   encoding = "UTF-8")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }
toy2 <- read.tree(text="(((A:1,B:1):1.5,C:2.5):1.5,(D:3,(E:1.2,F:1.2):1.8):1);")
data(east10, package = "bGMYC4", envir = environment())

say("── A. Побитовая сверка sampler3 с пакетом (V1 = bgmyc.lik) ──")
for (z in list(list(tr=toy2, sc=c(3,5,2)), list(tr=east10[[1]], sc=c(3,5,10)))) {
  tr <- z$tr; sc <- z$sc; st <- c2_start(tr, 0, 1.5, 0, 2, 2, tr$Nnode)
  set.seed(20261209)
  pk <- suppressMessages(bgmyc.singlephy(tr, mcmc=2000, burnin=200, thinning=10,
                                         py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL, scale=sc, start=NULL,
                                         likelihood=bgmyc.lik))
  set.seed(20261209)
  s3 <- c2_sampler3(bgmyc.dataprep(tr), 2000, 200, 10, 0, 1.5, 0, 2, 2, tr$Nnode,
                    sc, st, bgmyc.lik)
  say("Ntip ", ape::Ntip(tr), ": par identical ", identical(pk$par, s3$par),
      "; accept identical ", identical(pk$accept, s3$accept),
      "; max|Δpar| ", max(abs(pk$par - s3$par)))
}

say("\n── B. sampler5 на цели с известным ответом ──")
Ey <- 3; Ec <- 7; Expy <- 2.5; Expc <- 11
fake <- function(params, data) {
  if (params[4] <= 0 || params[5] <= 0) return(-Inf)
  Ey*log(params[4]) - params[4]*Expy + Ec*log(params[5]) - params[5]*Expc
}
d <- bgmyc.dataprep(toy2)
set.seed(20261209)
s5 <- c2_sampler5(d, m=200000, burnin=20000, thinning=20,
                  0, 1.5, 0, 2, 2, toy2$Nnode,
                  scale=c(20, 20, 2, 30, 30), start=c(0.75, 1, 3, 1, 0.5),
                  likelihood=fake)
for (k in 1:2) {
  sh <- c(Ey, Ec)[k]; rt <- c(Expy, Expc)[k]; x <- s5$lambda[, k]
  es <- if (requireNamespace("mcmcse", quietly=TRUE)) mcmcse::ess(x) else length(x)
  mcse <- sd(x)/sqrt(es)
  say("lambda", k, ": выборка mean ", round(mean(x),5), " (теория ", round(sh/rt,5),
      "), z = ", round((mean(x)-sh/rt)/mcse, 2),
      "; sd ", round(sd(x),5), " (теория ", round(sqrt(sh)/rt,5), ")",
      "; ESS ", round(es), "; accept ", round(s5$accept[3+k],3))
  say("   квантили 2.5/50/97.5: ",
      paste(round(quantile(x, c(.025,.5,.975)),4), collapse=" / "),
      " | теория ", paste(round(qgamma(c(.025,.5,.975), sh, rt),4), collapse=" / "))
}
say("py mean ", round(mean(s5$par[,1]),4), " (ожидаю ~0.75); pc mean ",
    round(mean(s5$par[,2]),4), " (ожидаю ~1.0)")

say("\n── C. Детерминированный мини-2x2 на toy2 (сетка по py,pc) ──")
npy <- 60; npc <- 80
pyg <- (seq_len(npy)-0.5)*1.5/npy; pcg <- (seq_len(npc)-0.5)*2/npc
dc <- c2_attach(bgmyc.dataprep(toy2)); ths <- 2:toy2$Nnode
lse <- function(v) { m <- max(v); m + log(sum(exp(v-m))) }
LL <- list(V1=c(), V3=c(), V4=c())
for (t in ths) {
  a1 <- a3 <- a4 <- numeric(0)
  for (py in pyg) for (pc in pcg) {
    p <- c(py, pc, t)
    a1 <- c(a1, c2_v1(p,dc)); a3 <- c(a3, c2_v3(p,dc)); a4 <- c(a4, c2_v4(p,dc))
  }
  LL$V1 <- c(LL$V1, lse(a1)); LL$V3 <- c(LL$V3, lse(a3)); LL$V4 <- c(LL$V4, lse(a4))
}
P <- lapply(LL, function(v) exp(v - lse(v)))
for (nm in names(P)) say(nm, ": p(t=2..5) = ", paste(round(P[[nm]],5), collapse=" / "),
                         "; argmax t = ", ths[which.max(P[[nm]])])
r <- P$V4 / P$V3
say("отношение (p4/p3) при t=2 к t=3: ", round(r[1]/r[2], 6), " (теория 1.265626)")
gE <- function(E) lgamma(E) - E*log(E) + E
say("теория g: ", paste(round(sapply(ths, function(t) gE(t-1)+gE(6-t)), 7), collapse=" / "))
writeLines(out, "benchmarks/notes/c2_sampler_check.txt", useBytes = TRUE)