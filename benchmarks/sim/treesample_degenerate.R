## ══ 1.5d-iv: положительный контроль вырожденной VI-медианы ═══════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ.
## ОБЪЯВЛЕНО ДО ПРОГОНА:
##   Пул: 5 iid rcoal(50), метки sample() на каждое дерево (конфликт по построению)
##   Цепи: mcmc 20000 / burnin 2000 / thinning 20 -> 900 выборок на дерево, 4500 в пуле
##   Приоры: py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL (канон пакета, не py2=2)
##   scale = c(20,10,5) (умолчание); cores=1 (правило 10)
##   Зёрна 1..5
##   КРИТЕРИЙ 1: хотя бы одно зерно даёт n_clusters == 2 при expected_vi > 0.1,
##     и bgmyc.treesample(..., median=<этот>) выдаёт предупреждение "degenerate";
##     на невырожденных пулах предупреждения о вырожденности быть не должно
##   КРИТЕРИЙ 2: одиночное дерево того же пула (bgmyc.chains, 4 цепи) НЕ вырождено
##   Если вырожденных пулов 0 из 5 — фиксируем честно, не подгоняем конфигурацию
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
ND <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE)
for (f in c("bgmyc.treesample","bgmyc.multiphylo","bgmyc.partitions",
            "bgmyc.median","bgmyc.chains"))
  if (!exists(f, envir = asNamespace("bGMYC4"))) stop("нет ", f, " — devtools::load_all()")
LOG <- file.path(ND,"treesample_degenerate.txt"); out <- character(0)
say <- function(...){ s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("1.5d-iv положительный контроль. ", format(Sys.time()))

n <- 50L; k <- 5L; labs <- paste0("t", seq_len(n))
MM <- 20000L; BI <- 2000L; TH <- 20L
rows <- list(); hit <- NULL
for (sd in 1:5) {
  set.seed(sd)
  trs <- lapply(seq_len(k), function(i) { t <- ape::rcoal(n)
  t$tip.label <- sample(labs); t })
  res <- bGMYC4::bgmyc.multiphylo(trs, mcmc=MM, burnin=BI, thinning=TH,
                                  py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL,
                                  scale=c(20,10,5), cores=1L, seed=1000L+sd)
  if (sd == 1L) { say("\n── структура результата multiphylo (seed 1) ──")
    say(paste(capture.output(str(res, max.level=1)), collapse="\n")) }
  p <- bGMYC4::bgmyc.partitions(res)
  m <- bGMYC4::bgmyc.median(p)
  nc <- m[["n_clusters"]]; ev <- m[["expected_vi"]]
  deg <- isTRUE(nc <= 2L) && is.finite(ev) && ev > 0.1
  w <- tryCatch({ bGMYC4::bgmyc.treesample(trs, median=m, thresholds=0.2, n_pairs=40)
    FALSE },
    warning = function(wn) grepl("degenerate", conditionMessage(wn)))
  say("seed ", sd, ": кластеров ", nc, "; expected VI ", round(ev,4),
      "; U ", p[["n_unique"]], "; вырождена ", deg, "; предупреждение ", w)
  rows[[sd]] <- data.frame(seed=sd, n_clusters=nc, expected_vi=ev,
                           n_unique=p[["n_unique"]], degenerate=deg, warned=w)
  if (deg && is.null(hit)) hit <- list(seed=sd, trees=trs, median=m)
}
D <- do.call(rbind, rows)
write.csv(D, file.path(SD,"treesample_degenerate.csv"), row.names=FALSE)
say("\nВырожденных пулов: ", sum(D$degenerate), " из 5; предупреждений: ", sum(D$warned))
if (!any(D$degenerate)) {
  say("КРИТЕРИЙ 1 НЕ ДОСТИГНУТ: вырожденных пулов нет. Фиксируем, конфигурацию не подгоняем.")
} else {
  stopifnot(all(D$degenerate == D$warned))
  say("КРИТЕРИЙ 1: предупреждение срабатывает точно на вырожденных пулах — ПРОЙДЕНО")
  say("\n── КРИТЕРИЙ 2: одиночное дерево пула seed ", hit$seed, " ──")
  r1 <- bGMYC4::bgmyc.chains(hit$trees[[1L]], mcmc=MM, burnin=BI, thinning=TH,
                             py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL,
                             scale=c(20,10,5), nchains=4L, cores=1L, seed=777L)
  p1 <- bGMYC4::bgmyc.partitions(r1); m1 <- bGMYC4::bgmyc.median(p1)
  say("одиночное дерево: кластеров ", m1[["n_clusters"]],
      "; expected VI ", round(m1[["expected_vi"]],4), "; U ", p1[["n_unique"]])
  stopifnot(m1[["n_clusters"]] > 2L)
  say("КРИТЕРИЙ 2: одиночное дерево не вырождено — ПРОЙДЕНО")
  say("\nВЫВОД: вырожденная медиана — свойство КОНФЛИКТА пула, не ответа модели.")
}
say("Готово: ", format(Sys.time()))