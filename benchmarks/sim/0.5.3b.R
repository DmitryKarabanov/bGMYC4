## ══ 0.5 · Проверка: теряется ли точность в маргинализации + single-linkage ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape)})
desc_tips <- function(tr) { nt <- ape::Ntip(tr); e <- ape::reorder.phylo(tr,"postorder")$edge
d <- vector("list", nt + tr$Nnode); for (i in seq_len(nt)) d[[i]] <- i
for (k in seq_len(nrow(e))) d[[e[k,1]]] <- c(d[[e[k,1]]], d[[e[k,2]]]); d }
part_at <- function(tr, dat, ti, D) { nt <- ape::Ntip(tr); cl <- integer(nt)
mr <- dat$mrca.nodes[[ti]]; for (i in seq_along(mr)) cl[D[[nt + mr[i]]]] <- i
sg <- which(cl == 0L); if (length(sg)) cl[sg] <- length(mr) + seq_along(sg)
names(cl) <- tr$tip.label; cl }
cl_point <- function(pe, sq) { v <- integer(length(sq)); names(v) <- sq
for (i in seq_along(pe)) v[pe[[i]]] <- i; v }
SC0 <- list("20" = c(0.615,49.639,3.706), "40" = c(3.100,72.344,7.695))
SC <- list()
for (S in c(20L, 40L)) {
  tr <- sim_s1a(S, seed = 1000L*S + 1L, crown_mode = "shared")$tree
  sc <- SC0[[as.character(S)]]; sgn <- c(-1,-1,1); prev <- NULL
  for (i in 1:6) { set.seed(42)
    a <- suppressMessages(bgmyc.singlephy(tr, mcmc=3000, burnin=300, thinning=10,
                                          py1=0,py2=1.5,pc1=0,pc2=2,t1=2,t2=NULL, scale=sc, start=NULL,
                                          likelihood=bgmyc.lik_fast))$accept
    if (!is.null(prev)) for (k in 1:3) if (abs(a[k]-.30)>abs(prev[k]-.30)) sgn[k] <- -sgn[k]
    prev <- a; sc <- pmax(0.05, sc*exp(sgn*2*(a-.30))) }
  SC[[as.character(S)]] <- sc
  cat("S=",S,": scale ", paste(sprintf("%.10g", sc), collapse="/"), "\n", sep="")
}
saveRDS(SC, file.path(SD, "scale_shared_exact.rds"))
for (job in list(c(20,4), c(20,19), c(20,10), c(20,13), c(40,14))) {
  S <- job[1]; r <- job[2]
  s <- sim_s1a(S, seed = 1000L*S + r, crown_mode = "shared"); tr <- s$tree
  tv <- s$truth[tr$tip.label]; dat <- bgmyc.dataprep(tr); D <- desc_tips(tr)
  set.seed(2000L*S + r)
  res <- suppressMessages(bgmyc.singlephy(tr, mcmc=50000, burnin=5000, thinning=50,
                                          py1=0,py2=1.5,pc1=0,pc2=2,t1=2,t2=NULL, scale=SC[[as.character(S)]],
                                          start=NULL, likelihood=bgmyc.lik_fast))
  th <- res$par[,3]; tb <- sort(table(th), decreasing=TRUE)
  mod <- as.integer(names(tb)[1]); med <- as.integer(median(th))
  pm <- spec.probmat(res)
  sw <- vapply(c(0.01,0.05,0.1,0.3,0.5), function(ct) pair_f1(tv,
                                                              cl_point(suppressWarnings(bgmyc.point(pm,ct)), rownames(pm))), numeric(1))
  fm <- pair_f1(tv, part_at(tr,dat,mod,D)[names(tv)])
  fd <- pair_f1(tv, part_at(tr,dat,med,D)[names(tv)])
  cat("── S=",S," r",r,": порог sd ", round(sd(th),2),
      "; q025/50/975 = ", paste(quantile(th,c(.025,.5,.975)), collapse="/"),
      "; доля моды ", round(100*as.numeric(tb[1])/length(th),1), " %\n", sep="")
  cat("   F1 маргинальной оценки 0.01/0.05/0.1/0.3/0.5: ",
      paste(round(sw,4), collapse=" / "), "\n", sep="")
  cat("   F1 разбиения на МОДАЛЬНОМ пороге (", mod, "): ", round(fm,4),
      "; на МЕДИАННОМ (", med, "): ", round(fd,4), "\n", sep="")
}