## ── 0.6a-fix 
library(ape)
FA <- "C:/GEN/bosmina_data/Bosmina.fasta"
TR <- "C:/GEN/bosmina_data/Bosmina.tree"
TS <- "C:/GEN/bosmina_data/Bosmina.trees"

out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }

## A. Правильное декодирование
dna <- ape::read.FASTA(FA)
ch  <- as.character(dna)                      # метод DNAbin на списке целиком
M   <- if (is.list(ch)) do.call(rbind, ch) else ch
say("Матрица: ", nrow(M), " × ", ncol(M))
say("Алфавит: ", paste(sort(unique(as.vector(M))), collapse = " "))

amb <- apply(M, 1, function(z) sum(!z %in% c("a","c","g","t")))
say("Неоднозначностей на последовательность: медиана ", median(amb),
    ", максимум ", max(amb), "; полностью чистых: ", sum(amb == 0), " из ", nrow(M))

s1 <- apply(M, 1, paste, collapse = "")
say("Уникальных гаплотипов (буквы): ", length(unique(s1)))
sz <- table(match(s1, unique(s1)))
say("Распределение размеров гаплотипов (размер:сколько): ",
    paste(names(table(sz)), as.integer(table(sz)), sep=":", collapse=" "))

keep <- apply(M, 2, function(z) all(z %in% c("a","c","g","t")))
say("Полностью чистых позиций: ", sum(keep), " из ", ncol(M))
if (any(keep)) {
  s2 <- apply(M[, keep, drop = FALSE], 1, paste, collapse = "")
  say("Гаплотипов по чистым позициям: ", length(unique(s2)))
}

## B. Диагностика меток
tree <- ape::read.nexus(TR)
lf <- names(dna); lt <- tree$tip.label
say("Только в FASTA: ", length(setdiff(lf, lt)),
    "; только в дереве: ", length(setdiff(lt, lf)))
say("Примеры только в FASTA: ", paste(head(setdiff(lf, lt), 4), collapse = " | "))
say("Примеры только в дереве: ", paste(head(setdiff(lt, lf), 4), collapse = " | "))
hdr <- grep("^>", readLines(FA), value = TRUE)
say("Заголовки FASTA как есть: ", paste(head(hdr, 3), collapse = " | "))
norm <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))
say("После нормализации совпадают: ", setequal(norm(lf), norm(lt)))
say("Дубли меток: FASTA ", sum(duplicated(lf)), ", дерево ", sum(duplicated(lt)))

## C. Стартовое дерево и отжиг
txt <- readLines(TS)
tn  <- grep("^[[:space:]]*tree[[:space:]]", txt, value = TRUE)
say("Строк tree: ", length(tn))
say("Первые имена: ", paste(substr(head(tn, 2), 1, 45), collapse = " | "))
say("Последнее имя: ", substr(tail(tn, 1), 1, 45))

writeLines(out, "C:/GEN/bGMYC4/benchmarks/bosmina/recon.txt")
say("Отчёт сохранён.")

## ── 0.6b  Цепь BEAST2 и метки 
library(ape)
FA <- "C:/GEN/bosmina_data/Bosmina.fasta"
TR <- "C:/GEN/bosmina_data/Bosmina.tree"
TS <- "C:/GEN/bosmina_data/Bosmina.trees"
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)

out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }

## A. Точное правило сопоставления меток
dna  <- ape::read.FASTA(FA)
tree <- ape::read.nexus(TR)
lf <- names(dna); lt <- tree$tip.label
map1 <- gsub("|", "_", lf, fixed = TRUE)
say("Правило '|' -> '_' : точное совпадение множеств = ", setequal(map1, lt),
    "; совпадение порядка = ", identical(map1, lt))
say("Коллизий после замены: ", sum(duplicated(map1)))
if (!setequal(map1, lt)) {
  map2 <- gsub("[^A-Za-z0-9_]", "_", lf)
  say("Общее правило (прочие символы -> '_'): ", setequal(map2, lt))
}

## B. Трассировка lnP
txt <- readLines(TS)
tn  <- grep("^[[:space:]]*tree[[:space:]]", txt, value = TRUE)
gen <- as.numeric(sub("STATE_", "", regmatches(tn, regexpr("STATE_[0-9]+", tn))))
lnP <- as.numeric(sub("lnP=", "", regmatches(tn, regexpr("lnP=[-0-9.eE+]+", tn))))
say("Деревьев: ", length(tn), "; поколения от ", min(gen), " до ", max(gen))

x <- lnP[-1]                       # без STATE_0
w <- split(x, cut(seq_along(x), 10, labels = FALSE))
say("Среднее lnP по 10 окнам (без STATE_0):")
say(paste(round(vapply(w, mean, numeric(1)), 1), collapse = " | "))
say("Разница 10-го и 9-го окна: ", round(mean(w[[10]]) - mean(w[[9]]), 2))
say("Разница 10-го и 5-го окна: ", round(mean(w[[10]]) - mean(w[[5]]), 2))

if (requireNamespace("mcmcse", quietly = TRUE)) {
  say("ESS(lnP) вся цепь без STATE_0: ", round(mcmcse::ess(x)))
  say("ESS(lnP) после отжига 20%:     ", round(mcmcse::ess(x[201:1000])))
  say("ESS(lnP) после отжига 50%:     ", round(mcmcse::ess(x[501:1000])))
}

pdf(file.path(DIR, "beast_lnP_trace.pdf"), width = 10, height = 6)
plot(gen[-1], x, type = "l", xlab = "поколение", ylab = "lnP",
     main = "BEAST2: трассировка совместного апостериора")
abline(v = 2.01e6, col = "red", lty = 2)
legend("bottomright", "отжиг 20%", col = "red", lty = 2, bty = "n")
dev.off()
write.csv(data.frame(generation = gen, lnP = lnP),
          file.path(DIR, "beast_lnP.csv"), row.names = FALSE)

## C. Гаплотипы: аутгруппа и босмины
M   <- do.call(rbind, as.character(dna))
hap <- apply(M, 1, paste, collapse = "")
names(hap) <- map1
hap <- hap[lt]                     # порядок как в дереве
og  <- grep("Bosminopsis", lt, ignore.case = TRUE)
hid <- match(hap, unique(hap))
say("Аутгруппа: ", paste(lt[og], collapse = "; "))
say("Уникальных гаплотипов в аутгруппе: ", length(unique(hid[og])))
say("Уникальных гаплотипов Bosmina:     ", length(unique(hid[-og])))
say("Общих гаплотипов у аутгруппы и Bosmina: ",
    length(intersect(unique(hid[og]), unique(hid[-og]))))

write.csv(data.frame(fasta_label = lf, tree_label = map1),
          file.path(DIR, "label_map.csv"), row.names = FALSE)
writeLines(out, file.path(DIR, "check_chain.txt"))
say("Сохранено: beast_lnP_trace.pdf, beast_lnP.csv, label_map.csv, check_chain.txt")

## ── 0.6c  Качество входного набора деревьев 
library(ape)
TS  <- "C:/GEN/bosmina_data/Bosmina.trees"
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }

trs <- ape::read.nexus(TS)
say("Прочитано: ", length(trs))
trs <- trs[-1]                 # убрать STATE_0
trs <- trs[201:1000]           # отжиг 20 % -> 800
say("После отжига: ", length(trs))

ogl <- grep("Bosminopsis", trs[[1]]$tip.label, ignore.case = TRUE, value = TRUE)
trs <- lapply(trs, function(t) ape::drop.tip(t, ogl))   # по ИМЕНАМ, не по индексам
n <- length(trs[[1]]$tip.label)
say("Типсов Bosmina: ", n)

dep <- c(0.02, 0.05, 0.10, 0.20, 0.40)
fun <- function(t) {
  bt <- ape::branching.times(t); H <- max(bt)
  kids <- split(t$edge[, 2], t$edge[, 1])
  ch <- sum(vapply(kids, function(k) all(k <= n), logical(1)))
  ltt <- vapply(dep * H, function(d) n - sum(bt <= d), numeric(1))
  c(H, sum(t$edge.length), ch, ltt)
}
S <- t(vapply(trs, fun, numeric(3 + length(dep))))
colnames(S) <- c("root_height", "total_length", "cherries", paste0("LTT_", dep*100, "pct"))

say(sprintf("  %-14s %12s %10s %8s %8s", "статистика", "среднее", "SD", "ESS", "ESS/n"))
if (requireNamespace("mcmcse", quietly = TRUE)) {
  for (j in seq_len(ncol(S))) {
    e <- mcmcse::ess(S[, j])
    say(sprintf("  %-14s %12.3f %10.3f %8.1f %8.3f",
                colnames(S)[j], mean(S[, j]), sd(S[, j]), e, e/nrow(S)))
  }
}
write.csv(S, file.path(DIR, "tree_stats.csv"), row.names = FALSE)

pdf(file.path(DIR, "tree_stats_trace.pdf"), width = 11, height = 8)
par(mfrow = c(2, 2))
for (j in c(1, 2, 3, 6)) plot(S[, j], type = "l", xlab = "выборка",
                              ylab = colnames(S)[j], main = colnames(S)[j])
dev.off()
writeLines(out, file.path(DIR, "check_trees.txt"))
say("Сохранено: tree_stats.csv, tree_stats_trace.pdf, check_trees.txt")

## ── 0.6d  ESS разбиений + проверка автокорреляции 
library(ape)
TS  <- "C:/GEN/bosmina_data/Bosmina.trees"
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
out <- character(0); say <- function(...) {s<-paste0(...); cat(s,"\n"); out<<-c(out,s)}

trs <- ape::read.nexus(TS)[-1]
trs <- trs[201:1000]
ogl <- grep("Bosminopsis", trs[[1]]$tip.label, ignore.case=TRUE, value=TRUE)
trs <- lapply(trs, function(t) ape::drop.tip(t, ogl))
n <- length(trs[[1]]$tip.label); nt <- length(trs)
say("Деревьев: ", nt, "; типсов: ", n)

## A. Проверка автокорреляции
S <- t(vapply(trs, function(t){
  bt <- ape::branching.times(t)
  kids <- split(t$edge[,2], t$edge[,1])
  c(max(bt), sum(t$edge.length),
    sum(vapply(kids, function(k) all(k <= n), logical(1))))
}, numeric(3)))
colnames(S) <- c("root_height","total_length","cherries")
say("Автокорреляция, лаг 1 / 5 / 20:")
for (j in 1:3) {
  a <- acf(S[, j], lag.max = 20, plot = FALSE)$acf
  say(sprintf("  %-13s %.3f / %.3f / %.3f", colnames(S)[j], a[2], a[6], a[21]))
}

## B. Подготовка деревьев (один раз)
prep <- lapply(trs, function(t){
  t <- ape::reorder.phylo(t, "cladewise")
  d <- ape::node.depth.edgelength(t)
  H <- max(d[1:n]); nn <- n + t$Nnode
  pa <- integer(nn); pa[t$edge[,2]] <- t$edge[,1]
  list(e = t$edge, ht = H - d, nn = nn, root = n + 1L)
})

cr_of <- function(p, th) {
  cr <- integer(p$nn); cr[p$root] <- p$root
  for (k in seq_len(nrow(p$e))) {
    v <- p$e[k,2]; q <- p$e[k,1]
    cr[v] <- if (p$ht[q] > th) v else cr[q]
  }
  cr[1:n]
}

## C. Разбиения при фиксированных порогах
thr <- c(2, 5, 10, 20)
set.seed(42)
pr <- cbind(sample.int(n, 600, TRUE), sample.int(n, 600, TRUE))
pr <- pr[pr[,1] != pr[,2], , drop=FALSE][1:200, , drop=FALSE]

K <- matrix(NA_real_, nt, length(thr))
P <- array(NA_real_, dim = c(nt, nrow(pr), length(thr)))
for (i in seq_len(nt)) for (j in seq_along(thr)) {
  cid <- cr_of(prep[[i]], thr[j])
  K[i,j] <- length(unique(cid))
  P[i,,j] <- as.numeric(cid[pr[,1]] == cid[pr[,2]])
}

say("Порог | кластеров (среднее) | ESS числа кластеров | ESS пар: медиана [мин–макс] | информ. пар")
for (j in seq_along(thr)) {
  eK <- mcmcse::ess(K[,j])
  p  <- colMeans(P[,,j]); inf <- which(p > 0.05 & p < 0.95)
  eP <- if (length(inf)) apply(matrix(P[,inf,j], nrow=nt), 2, mcmcse::ess) else NA
  say(sprintf("  %2.0f млн | %8.1f | %7.1f | %6.1f [%5.1f–%5.1f] | %d из %d",
              thr[j], mean(K[,j]), eK,
              median(eP, na.rm=TRUE), min(eP, na.rm=TRUE), max(eP, na.rm=TRUE),
              length(inf), nrow(pr)))
}
write.csv(K, file.path(DIR, "clusters_by_threshold.csv"), row.names=FALSE)
writeLines(out, file.path(DIR, "check_delim_ess.txt"))
say("Сохранено: clusters_by_threshold.csv, check_delim_ess.txt")

## ── 0.6e  Целостность гаплотипов + прицельные пары 
library(ape); library(bGMYC4)
FA  <- "C:/GEN/bosmina_data/Bosmina.fasta"
TS  <- "C:/GEN/bosmina_data/Bosmina.trees"
DIR <- "C:/GEN/bGMYC4/benchmarks/bosmina"
out <- character(0); say <- function(...) {s<-paste0(...); cat(s,"\n"); out<<-c(out,s)}

trs <- ape::read.nexus(TS)[-1]; trs <- trs[201:1000]
ogl <- grep("Bosminopsis", trs[[1]]$tip.label, ignore.case=TRUE, value=TRUE)
trs <- lapply(trs, function(t) ape::drop.tip(t, ogl))
ref <- trs[[1]]; labs <- ref$tip.label; n <- length(labs); nt <- length(trs)

## карта гаплотипов, выровненная по дереву
dna <- ape::read.FASTA(FA)
sq  <- apply(do.call(rbind, as.character(dna)), 1, paste, collapse="")
names(sq) <- gsub("|", "_", names(dna), fixed=TRUE)
hap <- match(sq[labs], unique(sq[labs]))
tg  <- table(hap); multi <- as.integer(names(tg)[tg > 1])
say("Типсов: ", n, "; гаплотипов: ", length(tg), "; многоэкземплярных: ", length(multi))

## приведение всех деревьев к порядку меток первого
prep <- lapply(trs, function(t){
  t <- ape::reorder.phylo(t, "cladewise")
  d <- ape::node.depth.edgelength(t); H <- max(d[1:n])
  list(e=t$edge, ht=H-d, nn=n+t$Nnode, root=n+1L, ord=match(labs, t$tip.label))
})
cr_of <- function(p, th){
  cr <- integer(p$nn); cr[p$root] <- p$root
  for (k in seq_len(nrow(p$e))) { v<-p$e[k,2]; q<-p$e[k,1]
  cr[v] <- if (p$ht[q] > th) v else cr[q] }
  cr[1:n][p$ord]
}

thr <- c(2, 5, 10, 20)
desc <- bGMYC4:::.tip_descendants(ref)
d0   <- ape::node.depth.edgelength(ref); H0 <- max(d0[1:n]); ht0 <- H0 - d0
kids <- split(ref$edge[,2], ref$edge[,1])
pick <- function(ch) if (ch <= n) ch else sample(desc[[ch-n]], 1)

say("Порог | гаплотипов разорвано (среднее из ", length(multi), ") | особей затронуто | ESS пар | p≈0 / p≈1 / средних")
for (th in thr) {
  ## прицельные пары: MRCA в окне [0.5*th, 2*th]
  cand <- which(ht0[(n+1):(n+ref$Nnode)] >= 0.5*th & ht0[(n+1):(n+ref$Nnode)] <= 2*th)
  set.seed(42)
  cand <- sample(cand, min(200, length(cand)))
  pr <- t(vapply(cand, function(v){
    k <- kids[[as.character(n+v)]]; c(pick(k[1]), pick(k[2]))
  }, integer(2)))
  
  P <- matrix(NA_real_, nt, nrow(pr)); split_n <- numeric(nt); aff <- numeric(nt)
  for (i in seq_len(nt)) {
    cid <- cr_of(prep[[i]], th)
    P[i,] <- as.numeric(cid[pr[,1]] == cid[pr[,2]])
    nc <- tapply(cid, hap, function(z) length(unique(z)))
    split_n[i] <- sum(nc[as.character(multi)] > 1)
    aff[i] <- sum(tg[as.character(multi)][nc[as.character(multi)] > 1])
  }
  p <- colMeans(P)
  eP <- apply(P[, p>0.05 & p<0.95, drop=FALSE], 2, mcmcse::ess)
  say(sprintf("  %2.0f млн | %6.1f | %6.1f | ESS медиана %6.1f [%5.1f–%5.1f], пар %d | %d / %d / %d",
              th, mean(split_n), mean(aff),
              if(length(eP)) median(eP) else NA,
              if(length(eP)) min(eP) else NA, if(length(eP)) max(eP) else NA, length(eP),
              sum(p<0.05), sum(p>0.95), sum(p>=0.05 & p<=0.95)))
}
writeLines(out, file.path(DIR, "check_haplotypes.txt"))
say("Сохранено: check_haplotypes.txt")

