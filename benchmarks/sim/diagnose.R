## ══ 0.5 · 0.5.2d. Структура или оценка? λ_c по видам + скан по порогу + shared ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape)})
o6 <- character(0); say6 <- function(...) { s <- paste0(...); cat(s, "\n"); o6 <<- c(o6, s) }
desc_tips <- function(tr) {
  nt <- ape::Ntip(tr); e <- ape::reorder.phylo(tr, "postorder")$edge
  d <- vector("list", nt + tr$Nnode)
  for (i in seq_len(nt)) d[[i]] <- i
  for (k in seq_len(nrow(e))) d[[e[k, 1]]] <- c(d[[e[k, 1]]], d[[e[k, 2]]])
  d
}
part_at <- function(tr, dat, ti, D) {
  nt <- ape::Ntip(tr); cl <- integer(nt); mr <- dat$mrca.nodes[[ti]]
  for (i in seq_along(mr)) cl[D[[mr[i]]]] <- i
  sg <- which(cl == 0L); if (length(sg)) cl[sg] <- length(mr) + seq_along(sg)
  names(cl) <- tr$tip.label; cl
}
lam_by_species <- function(tr, truth) {
  bt <- ape::branching.times(tr); sp <- split(names(truth), truth)
  v <- vapply(sp, function(tp) { n <- length(tp); if (n < 2L) return(NA_real_)
  2 * (1 - 1/n) / bt[as.character(ape::getMRCA(tr, tp))] }, numeric(1))
  v[!is.na(v)]
}
cl_point <- function(pe, seqs) { v <- integer(length(seqs)); names(v) <- seqs
for (i in seq_along(pe)) v[pe[[i]]] <- i; v }
best_f1 <- function(pm, tv) max(vapply(c(0.01,0.05,0.1,0.3,0.5), function(ct)
  pair_f1(tv, cl_point(suppressWarnings(bgmyc.point(pm, ct)), rownames(pm))), numeric(1)))
SC <- list("20" = c(0.615,49.639,3.706), "40" = c(3.100,72.344,7.695), "60" = c(2.357,42.130,8.934))
for (S in c(20L, 40L, 60L)) for (mode in c("stem", "shared")) {
  s <- sim_s1a(S, seed = 1000L*S + 1L, crown_mode = mode); tr <- s$tree
  tv <- s$truth[tr$tip.label]; dat <- bgmyc.dataprep(tr)
  if (is.null(dat$mrca.nodes)) { say6("!! поля mrca.nodes нет; names(dat): ",
                                      paste(names(dat), collapse=", ")); next }
  dat$.fastcache <- new.env(parent = emptyenv()); D <- desc_tips(tr)
  lr <- lam_by_species(tr, s$truth)
  set.seed(42)
  r <- suppressMessages(bgmyc.singlephy(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                                        py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                        scale = SC[[as.character(S)]], start = NULL, likelihood = bgmyc.lik_fast))
  pm <- spec.probmat(r); bf <- best_f1(pm, tv)
  ra <- suppressMessages(checkrates(r))
  pyh <- median(r$par[,1]); pch <- median(r$par[,2])
  tis <- 2:length(dat$n)
  sc_true <- vapply(tis, function(ti) bgmyc.lik_fast(c(1, 1, ti), dat), numeric(1))
  sc_fit  <- vapply(tis, function(ti) bgmyc.lik_fast(c(pyh, pch, ti), dat), numeric(1))
  ti_t <- tis[which.max(sc_true)]; ti_f <- tis[which.max(sc_fit)]
  p_t <- part_at(tr, dat, ti_t, D)[names(tv)]; p_f <- part_at(tr, dat, ti_f, D)[names(tv)]
  say6("── S=", S, " [", mode, "]: λ_c по видам min/med/max = ",
       paste(round(range(lr)[1:2], 1), collapse="/"), "/", round(max(lr),1),
       "; разброс x", round(max(lr)/min(lr), 1))
  say6("   цепь: py ", round(pyh,3), "; pc ", round(pch,3), " (истина 1/1); F1 ",
       round(bf,4), "; кластеров ", length(suppressWarnings(bgmyc.point(pm,0.05))),
       " (истина ", S, "); accept ", paste(round(r$accept,2), collapse="/"),
       "; разрыв скоростей ", round(median(ra[,"lambda.coal"])/median(ra[,"lambda.div"]),2))
  say6("   СКАН при истинных py=pc=1: порог ", ti_t, "; видов ", length(unique(p_t)),
       "; F1 ", round(pair_f1(tv, p_t),4))
  say6("   СКАН при подобранных ", round(pyh,2), "/", round(pch,2), ": порог ", ti_f,
       "; видов ", length(unique(p_f)), "; F1 ", round(pair_f1(tv, p_f),4))
}
writeLines(o6, file.path(SD, "step05f.txt"), useBytes = TRUE)