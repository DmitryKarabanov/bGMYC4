## ══ 1.5d: валидация bgmyc.treesample ═════════════════════════════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ.
## ВОРОТА (объявлены до прогона):
##   A. Bosmina: воспроизвести якоря bulk ESS и целостность гаплотипов
##   B. Независимый пул 2000 iid rcoal(601) СО СЛУЧАЙНОЙ ПЕРЕСТАНОВКОЙ МЕТОК:
##      обменность меток (max частота пары-вишни < 50 при ожидаемой ~2.2);
##      bulk/n >= 0.80 по всем статистикам и порогам;
##      НЕТ предупреждения о вырожденной медиане
##   C. Отрицательный контроль: Bosmina-медиана (36 линий) не должна тревожить
## ПРИМЕЧАНИЯ:
##   1) "предупреждений нет" заменено на "нет вырожденной медианы": информационные
##      предупреждения (мало информативных пар) -- свойство пула, не провал.
##   2) ape::rcoal нумерует типсы в порядке обхода, соседние индексы -- сёстры.
##      Метки в индексном порядке наследуют это; измерено 10.12: max частота
##      пары-вишни 38 из 60 при ожидаемой 0.4, p_median 0.425 вместо 0.0168.
##      Перестановка меток даёт 4 и 0.0167. Фикстура обязана переставлять метки.
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
BD <- file.path(REPO,"benchmarks","bosmina"); ND <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE)
if (!exists("bgmyc.treesample", envir = asNamespace("bGMYC4")))
  stop("Сначала devtools::load_all()")
LOG <- file.path(ND,"treesample_validate.txt"); out <- character(0)
say <- function(...){ s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("1.5d валидация. ", format(Sys.time()))

## ── A. Bosmina ──
TS <- "C:/GEN/bosmina_data/Bosmina.trees"
trs <- ape::read.nexus(TS)[-1]; trs <- trs[201:1000]
ogl <- grep("Bosminopsis", trs[[1]]$tip.label, ignore.case=TRUE, value=TRUE)
trs <- lapply(trs, function(t) ape::drop.tip(t, ogl))
hv <- read.csv(file.path(BD,"haplotypes.csv"))
z <- bgmyc.treesample(trs, haplotypes=hv, thresholds=c(2,5,10,20), n_pairs=200, seed=42)
say("\n── A. Bosmina ──"); say(paste(capture.output(print(z)), collapse="\n"))
write.csv(z$stats, file.path(BD,"treesample_stats.csv"), row.names=FALSE)
write.csv(z$thresholds, file.path(BD,"treesample_thresholds.csv"), row.names=FALSE)
write.csv(z$haplotypes, file.path(BD,"treesample_haplotypes.csv"), row.names=FALSE)
write.csv(do.call(rbind, lapply(z$pairs, function(p) { p$pairs_ij <- NULL; as.data.frame(p) })),
          file.path(BD,"treesample_pairs.csv"), row.names=FALSE)
anchor <- c(root_height=780.4, total_length=68.7, cherries=663.1)
for (nm in names(anchor)) {
  v <- z$stats[["ess_bulk"]][z$stats[["statistic"]]==nm]
  say("якорь ", nm, ": ", round(v,1), " (ожидаю ", anchor[[nm]], ")")
  stopifnot(abs(v - anchor[[nm]]) < 0.1)
}
say("число линий bulk: ", paste(round(z$thresholds[["ess_bulk"]],1), collapse=" / "),
    " (ожидаю 89.5 / 146.3 / 220.8 / 244.5)")
stopifnot(max(abs(z$thresholds[["ess_bulk"]] - c(89.5,146.3,220.8,244.5))) < 0.1)
say("гаплотипы разорвано: ", paste(round(z$haplotypes[["broken_mean"]],2), collapse=" / "))
stopifnot(z$haplotypes[["broken_mean"]][1] < 0.4,
          all(z$haplotypes[["broken_mean"]][-1] == 0))
say("A. Bosmina: ЯКОРЯ ВОСПРОИЗВЕДЕНЫ")

## ── B. Независимый iid пул, метки переставлены ──
say("\n── B. Независимый пул: 2000 iid rcoal(601), метки sample() ──")
set.seed(20261210)
n <- 601L; nt <- 2000L; labs <- paste0("t", seq_len(n))
ti <- lapply(seq_len(nt), function(i) { t <- ape::rcoal(n); t$tip.label <- sample(labs); t })

## страж обменности меток (в пространстве МЕТОК, не индексов)
chf <- lapply(ti, function(t) {
  k <- split(t$edge[, 2], t$edge[, 1])
  k <- k[vapply(k, function(z) length(z) == 2 && all(z <= n), logical(1))]
  vapply(k, function(z) paste(sort(t$tip.label[z]), collapse = "|"), character(1))
})
tb <- table(unlist(chf)); mx <- max(tb); exp1 <- nt * 2/(3*(n-1))
say("обменность: max частота пары-вишни ", mx, " при ожидаемой ", round(exp1,2),
    "; топ-3: ", paste(names(tb)[order(-tb)][1:3], sort(tb, decreasing=TRUE)[1:3],
                       sep=":", collapse=" "))
stopifnot(mx < 50)

Hs <- vapply(ti, function(t) max(ape::branching.times(t)), numeric(1))
thr <- median(Hs) * c(0.02,0.05,0.10,0.20,0.40)
zi <- bgmyc.treesample(ti, thresholds=thr, n_pairs=200, seed=42)
say("пороги: ", paste(round(thr,4), collapse=" / "))
rs <- zi$stats[["ess_bulk"]] / nt; rk <- zi$thresholds[["ess_bulk"]] / nt
say("bulk/n статистики: min ", round(min(rs),3), "; медиана ", round(median(rs),3))
say("bulk/n пороги:     min ", round(min(rk),3), "; медиана ", round(median(rk),3))
stopifnot(all(rs >= 0.80), all(rk >= 0.80))
stopifnot(length(grep("degenerate", zi$warnings)) == 0L)
say("ESS/n >= 0.80 и нет вырожденной медианы: ПРОЙДЕНО")

## сверка маргинальной p с коалесцентной моделью (справочно, не ворота)
pred <- vapply(thr, function(th) { j <- 1/(th/2 + 1/n)
1 - (j-1)*(n+1)/((n-1)*(j+1)) }, numeric(1))
pi <- do.call(rbind, lapply(zi$pairs, function(p) { p$pairs_ij <- NULL; as.data.frame(p) }))
write.csv(pi, file.path(SD,"treesample_iid_pairs.csv"), row.names=FALSE)
say("пары по порогам (p_median против модели):")
for (i in seq_len(nrow(pi))) say(sprintf(
  "  th=%.4f nodes=%3d pairs=%3d inf=%3d p_med=%.4f (модель %.4f) p=[%.3f, %.3f]",
  pi[["threshold"]][i], pi[["n_nodes_window"]][i], pi[["n_pairs"]][i],
  pi[["n_informative"]][i], pi[["p_median"]][i], pred[i],
  pi[["p_min"]][i], pi[["p_max"]][i]))
if (length(zi$warnings)) {
  say("информационные предупреждения (допустимы, объяснены):")
  for (w in zi$warnings) say("  - ", w)
}
say("B. Независимый пул: ПРОЙДЕНО")

## ── C. Отрицательный контроль: Bosmina-медиана ──
say("\n── C. Отрицательный контроль: Bosmina-медиана ──")
fmd <- file.path(BD,"local_median_800hap.rds")
if (!file.exists(fmd)) stop("нет ", fmd)
md <- readRDS(fmd)
nc <- md[["n_clusters"]]; ev <- md[["expected_vi"]]
if (is.null(nc) || is.null(ev)) stop("в median-объекте нет n_clusters/expected_vi")
say("кластеров ", nc, "; expected VI ", round(ev,4))
zc <- bgmyc.treesample(trs, haplotypes=hv, median=md,
                       thresholds=c(2,5,10,20), n_pairs=200, seed=42)
stopifnot(length(grep("degenerate", zc$warnings)) == 0L)
say("предупреждения о вырожденности нет: ПРОЙДЕНО")
say("C. Отрицательный контроль: ПРОЙДЕНО")
say("\nГотово: ", format(Sys.time()))