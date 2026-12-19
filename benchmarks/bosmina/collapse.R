## ── 0.7  Карта гаплотипов, коллапс, дымовой тест ───────────────
library(ape); library(bGMYC4)
FA  <- "C:/GEN/bosmina_data/Bosmina.fasta"
TR  <- "C:/GEN/bosmina_data/Bosmina.tree"
TS  <- "C:/GEN/bosmina_data/Bosmina.trees"
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
out <- character(0); say <- function(...) {s<-paste0(...); cat(s,"\n"); out<<-c(out,s)}

## 1. Карта гаплотипов (представитель = лексикографически первая метка)
dna <- ape::read.FASTA(FA)
sq  <- apply(do.call(rbind, as.character(dna)), 1, paste, collapse="")
tl  <- gsub("|", "_", names(dna), fixed = TRUE)
tree <- ape::read.nexus(TR)
stopifnot(setequal(tl, tree$tip.label))
og   <- grep("Bosminopsis", tl, ignore.case = TRUE)
bos  <- setdiff(seq_along(tl), og)
h    <- match(sq[bos], unique(sq[bos])); lb <- tl[bos]
reps <- vapply(split(lb, h), function(z) sort(z)[1], character(1))
say("Гаплотипов Bosmina: ", length(reps))
map <- data.frame(haplotype_id = h, tree_label = lb,
                  is_representative = lb %in% reps, stringsAsFactors = FALSE)
map <- map[order(map$haplotype_id, map$tree_label), ]
write.csv(map, file.path(DIR, "haplotypes.csv"), row.names = FALSE)

## 2. Коллапс
ogl <- grep("Bosminopsis", tree$tip.label, ignore.case=TRUE, value=TRUE)
mcc_full <- ape::drop.tip(tree, ogl)
mcc_col  <- ape::drop.tip(tree, setdiff(tree$tip.label, reps))
say("MCC: ", length(mcc_full$tip.label), " -> ", length(mcc_col$tip.label), " типсов")
trs <- ape::read.nexus(TS)[-1]; trs <- trs[201:1000]
trs_col <- lapply(trs, function(t) ape::drop.tip(t, setdiff(t$tip.label, reps)))
class(trs_col) <- "multiPhylo"
say("Коллапсировано деревьев: ", length(trs_col))

## 3. Проверки пригодности
chk <- function(t, tag){
  term <- t$edge.length[t$edge[,2] <= length(t$tip.label)]
  say(tag, ": ультраметр=", ape::is.ultrametric(t), "; бинарн=", ape::is.binary(t),
      "; мин.терм=", format(min(term), digits=3), "; нулевых=", sum(term==0))
  d <- try(bGMYC4::bgmyc.dataprep(t), silent=TRUE)
  say("   dataprep: ", if (inherits(d,"try-error")) "ОШИБКА" else "принято")
}
chk(mcc_full, "MCC 601"); chk(mcc_col, "MCC 220")
saveRDS(trs_col, file.path(DIR,"trees_collapsed_800.rds"))
saveRDS(mcc_col, file.path(DIR,"mcc_collapsed.rds"))
saveRDS(mcc_full, file.path(DIR,"mcc_full.rds"))

## 4. Дымовой тест: 601 против 220, одно зерно
cfg <- list(mcmc=2000, burnin=200, thinning=20, py1=0, py2=1.5,
            pc1=0, pc2=2, t1=2, t2=NULL, scale=c(8,30,10), start=NULL)
run <- function(t, tag){
  set.seed(42)
  tm <- system.time(r <- do.call(bgmyc.singlephy, c(list(phylo=t), cfg)))
  say(tag, ": ", round(tm[["elapsed"]],1), " с; порог ", round(mean(r$par[,3]),2),
      "; HPD [", paste(hpd_discrete(r$par[,3]), collapse=", "),
      "]; accept ", paste(round(r$accept,3), collapse="/"))
  invisible(r)
}
run(mcc_full, "дым 601"); run(mcc_col, "дым 220")
writeLines(out, file.path(DIR,"step07.txt"))
say("Сохранено: haplotypes.csv, trees_collapsed_800.rds, mcc_*.rds, step07.txt")

## ── 0.7b  Настройка, сходимость, сравнение 
library(ape); library(bGMYC4)
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
out <- character(0); say <- function(...) {s<-paste0(...); cat(s,"\n"); out<<-c(out,s)}

mcc_full <- readRDS(file.path(DIR,"mcc_full.rds"))
mcc_col  <- readRDS(file.path(DIR,"mcc_collapsed.rds"))

## 1. Настройка scale между прогонами
tune <- function(tr, tag, scale = c(8,30,10), rounds = 4, m = 3000){
  for (k in seq_len(rounds)) {
    set.seed(100 + k)
    r <- suppressMessages(bgmyc.singlephy(tr, mcmc=m, burnin=500, thinning=30,
                                          py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL, scale=scale))
    a <- r$accept
    say(tag, " раунд ", k, ": scale=", paste(round(scale,1),collapse="/"),
        "  accept=", paste(round(a,3),collapse="/"))
    scale[1:2] <- scale[1:2] * exp(2*(0.30 - a[1:2]))
    scale[3]   <- scale[3]   * exp(2*(a[3] - 0.30))
    scale <- pmax(scale, c(0.5, 0.5, 1))
  }
  say(tag, " ИТОГ scale = ", paste(round(scale,2), collapse="/"))
  scale
}
sc_full <- tune(mcc_full, "601")
sc_col  <- tune(mcc_col,  "220")

## 2. Четыре цепи, полная длина, проверка сходимости
run4 <- function(tr, sc, tag){
  ch <- suppressMessages(bgmyc.chains(tr, mcmc=50000, burnin=5000, thinning=50,
                                      py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL, scale=sc,
                                      nchains=4, seed=42, cores=4, dispersed=TRUE))
  cv <- bgmyc.convergence(ch)
  say(tag, ": Rhat = ", paste(round(cv$rhat,3), collapse="/"),
      "; ESS = ", paste(round(cv$ess_total,0), collapse="/"))
  pl <- bgmyc.pool(ch); s <- summary(pl)
  say("   порог: среднее ", round(s$threshold["mean"],2),
      "; HPD [", s$threshold["hpd_lo"], ", ", s$threshold["hpd_hi"], "]",
      "; медиана ", s$threshold["median"])
  pm <- spec.probmat(pl)
  cl <- suppressWarnings(bgmyc.point(pm, 0.05))
  say("   кластеров при ppcutoff=0.05: ", length(cl))
  list(pooled=pl, pm=pm, clusters=cl, conv=cv)
}
res_full <- run4(mcc_full, sc_full, "601")
res_col  <- run4(mcc_col,  sc_col,  "220")

saveRDS(list(full=res_full, collapsed=res_col,
             scale_full=sc_full, scale_col=sc_col),
        file.path(DIR,"mcc_comparison.rds"))
writeLines(out, file.path(DIR,"step07b.txt"))
say("Сохранено: mcc_comparison.rds, step07b.txt")

## ── 0.7c  Устойчивость точечной оценки, ARI, приоры 
library(ape); library(bGMYC4)
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
out <- character(0); say <- function(...) {s<-paste0(...); cat(s,"\n"); out<<-c(out,s)}
res <- readRDS(file.path(DIR,"mcc_comparison.rds"))
map <- read.csv(file.path(DIR,"haplotypes.csv"), stringsAsFactors=FALSE)

## 1. Свип порога объединения
sw <- c(0.001,0.005,0.01,0.02,0.05,0.1,0.2,0.5,0.9)
for (nm in c("full","collapsed")) {
  k <- vapply(sw, function(p)
    length(suppressWarnings(bgmyc.point(res[[nm]]$pm, p))), integer(1))
  say(nm, ": ", paste(sprintf("%.3f:%d", sw, k), collapse="  "))
}

## 2. Разворачивание коллапса на 601 особь
rep2hap <- setNames(map$haplotype_id[map$is_representative],
                    map$tree_label[map$is_representative])
allmap  <- split(map$tree_label, map$haplotype_id)
cl_exp  <- lapply(res$collapsed$clusters,
                  function(l) unlist(allmap[as.character(unique(rep2hap[l]))],
                                     use.names=FALSE))

## 3. ARI / VI между ответами на одном наборе особей
labs <- rownames(res$full$pm)
v1 <- setNames(integer(length(labs)), labs); v2 <- v1
for (i in seq_along(res$full$clusters)) v1[res$full$clusters[[i]]] <- i
for (i in seq_along(cl_exp))            v2[cl_exp[[i]]]            <- i
say("Покрыто особей: full ", sum(v1>0), ", collapsed ", sum(v2>0), " из ", length(labs))
if (requireNamespace("aricode", quietly=TRUE)) {
  H <- aricode::entropy(v1,v2)
  say("ARI = ", round(aricode::ARI(v1,v2),4),
      "; VI = ", round(2*H$UV - H$U - H$V,4), " нат")
} else if (requireNamespace("mclust", quietly=TRUE)) {
  say("ARI = ", round(mclust::adjustedRandIndex(v1,v2),4))
} else say("Нужен aricode или mclust: install.packages('aricode')")

## 4. Сжатие приоров (насколько данные информативны)
for (nm in c("full","collapsed")) {
  p <- summary(res[[nm]]$pooled)$prior_check
  say(nm, ": сжатие py/pc/порог = ",
      paste(round(c(p$py$contraction,p$pc$contraction,p$th$contraction),3), collapse=" / "),
      "; краевая масса py = ", p$py$edge_mass)
}
writeLines(out, file.path(DIR,"step07c.txt"))
