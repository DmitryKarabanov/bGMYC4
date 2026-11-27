library(bGMYC4)
# проверка 1
b1 <- readRDS("benchmarks/bosmina/runs/batch01.rds")
pr <- bgmyc.spec(b1)$specprobs
cl <- strsplit(pr$cluster, "\t")

thr <- unlist(lapply(b1, function(r) r$par[, 3]), use.names = FALSE)
cat("Сумма P всех кластеров:", round(sum(pr$probability), 3),
    "| E[t]:", round(mean(thr), 3), "\n")

hi <- which(pr$probability > 0.5); sets <- cl[hi]
cat("\nКластеров с P>0.5:", length(hi), "| сумма P:", round(sum(pr$probability[hi]), 3),
    "\nСумма размеров:", sum(lengths(sets)),
    "| уникальных кончиков:", length(unique(unlist(sets))), "\n")
ov <- outer(seq_along(sets), seq_along(sets),
            Vectorize(function(i, j) length(intersect(sets[[i]], sets[[j]]))))
diag(ov) <- 0
cat("Пересекающихся пар:", sum(ov[upper.tri(ov)] > 0),
    "из", length(hi) * (length(hi) - 1) / 2, "\n")

for (k in order(lengths(cl), decreasing = TRUE)[1:5]) {
  cat("\n--- размер", length(cl[[k]]), "| P =", round(pr$probability[k], 3), "---\n")
  print(head(cl[[k]], 10))
  tok <- unlist(strsplit(cl[[k]], "_"))
  tok <- tok[nchar(tok) > 4 & !grepl("^[0-9]+$", tok)]
  print(head(sort(table(tok), decreasing = TRUE), 10))
}

# проверка 2
b1 <- readRDS("benchmarks/bosmina/runs/batch01.rds")
pr <- bgmyc.spec(b1)$specprobs
cl <- strsplit(pr$cluster, "\t")
hi <- which(pr$probability > 0.5)
tips <- b1[[1]]$tree$tip.label
left <- setdiff(tips, unique(unlist(cl[hi])))

cat("Мажоритарных кластеров:", length(hi), "| покрыто:", length(tips) - length(left),
    "| остаток:", length(left), "\n")
cat("Непокрытые кончики:\n"); print(left)

clean <- function(labs) {
  tok <- unlist(strsplit(labs, "_"))
  tok <- tok[nchar(tok) > 4 & !grepl("^[0-9]+$", tok) & !grepl("^[A-Z]{3}[0-9]{4}$", tok)]
  tok <- tok[!tok %in% c("Mexico","Canada","Colombia","Ecuador","Israel","Argentina","BOLD")]
  sort(table(tok), decreasing = TRUE)
}

ord <- hi[order(lengths(cl[hi]), decreasing = TRUE)]
summ <- do.call(rbind, lapply(ord, function(k) {
  tb <- clean(cl[[k]]); n <- length(tb)
  data.frame(size = length(cl[[k]]), P = round(pr$probability[k], 3),
             t1 = names(tb)[1],
             t2 = if (n > 1) names(tb)[2] else "-",
             t3 = if (n > 2) names(tb)[3] else "-")
}))
rownames(summ) <- NULL
cat("\n=== Состав мажоритарных кластеров ===\n"); print(summ)

cat("\n=== Три крупнейших — подробно ===\n")
for (k in ord[1:3]) {
  cat("\nразмер", length(cl[[k]]), "| P =", round(pr$probability[k], 3), "\n")
  print(head(clean(cl[[k]]), 10))
}

# проверка 3
b1 <- readRDS("benchmarks/bosmina/runs/batch01.rds")
pr <- bgmyc.spec(b1)$specprobs
cl <- strsplit(pr$cluster, "\t")
hi <- which(pr$probability > 0.5); sets <- cl[hi]
ord <- hi[order(lengths(cl[hi]), decreasing = TRUE)][1:3]
pm <- readRDS("benchmarks/bosmina/probmats_by_ntrees.rds")[["800"]]

dom <- c("huaronensis", "tubicen", "liederi")
for (i in 1:3) {
  k <- ord[i]; labs <- cl[[k]]
  other <- labs[!grepl(dom[i], labs, ignore.case = TRUE)]
  cat("\n=== кластер", length(labs), "| P =", round(pr$probability[k], 3),
      "| без '", dom[i], "':", length(other), "===\n")
  print(head(other, 12))
}

tips <- b1[[1]]$tree$tip.label
left <- setdiff(tips, unique(unlist(sets)))
cat("\n=== Куда тянутся непокрытые кончики ===\n")
for (tp in left) {
  best <- vapply(sets, function(s) max(pm[tp, s]), numeric(1))
  j <- which.max(best)
  cat(tp, "->", sets[[j]][1], "| размер группы", length(sets[[j]]),
      "| max P =", round(best[j], 3), "\n")
}
cat("\n=== Попарные P среди непокрытых ===\n")
print(round(pm[left, left], 3))

# проверка 4
pr <- bgmyc.spec(readRDS("benchmarks/bosmina/runs/batch01.rds"))$specprobs
cl <- strsplit(pr$cluster, "\t")
orph <- c("DNARA1652N21_Bosmina_Canada_BOLD_AEN5581","DNARA1820N21_Bosmina_Canada_BOLD_AEN5581",
          "LC215477_B_cf_longirostris","LC215478_B_cf_longirostris",
          "LC215479_B_cf_longirostris","LC215480_B_cf_longirostris","MW786945_B_fatalis")
hit <- which(vapply(cl, function(s) sum(orph %in% s) >= 2, logical(1)))
o <- hit[order(pr$probability[hit], decreasing = TRUE)]
print(head(data.frame(size = lengths(cl)[o],
                      n_orph = vapply(cl[o], function(s) sum(orph %in% s), integer(1)),
                      P = round(pr$probability[o], 4)), 12))
cat("Суммарная P кластеров с >=2 сирот:", round(sum(pr$probability[hit]), 3), "\n")
for (k in o[1:3]) {
  extra <- setdiff(cl[[k]], orph)
  cat("\nразмер", length(cl[[k]]), "| P =", round(pr$probability[k], 4),
      "| не-сирот:", length(extra), "\n")
  if (length(extra)) print(head(extra, 5))
}
