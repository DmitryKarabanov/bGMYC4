## ══ ESS-RECOUNT: пересчёт сохранённых цепей оценщиком Geyer ══════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. MCMC не запускается.
## ОБЪЯВЛЕНО ДО ПРОГОНА:
##   К1 (2.0c-L) перепроверяем по BULK ESS(t) >= 400; basic и tail — справочно
##   TAIL для порога t в ворота НЕ ставим: t дискретен, при массе моды > 95%
##     хвостовой индикатор вырождается в константу -> tail = NA (структурно)
##   Якорь: S20 r2 V2 t300 (200k), t -> basic 1002.2973 / bulk 864.7697 / tail 1279.0153
##   Старые mcmcse-числа сохраняем рядом, ничего не перезаписываем
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); ND <- file.path(REPO,"benchmarks","notes")
BD <- file.path(REPO,"benchmarks","bosmina"); D50 <- file.path(SD,"m50000")
options(warnPartialMatchDollar = TRUE)
if (!exists(".ess_basic", envir = asNamespace("bGMYC4")))
  stop("Сначала devtools::load_all() или devtools::install()")
trip <- function(x) c(basic = bGMYC4:::.ess_basic(x),
                      bulk  = bGMYC4:::.ess_bulk(x),
                      tail  = bGMYC4:::.ess_tail(x))
LOG <- file.path(ND,"ess_recount.txt"); out <- character(0)
say <- function(...){ s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("ESS-recount. Старт: ", format(Sys.time()))

rows <- list(); k <- 0L
for (run in c("50k","200k")) {
  dir <- if (run == "50k") D50 else SD
  csv <- if (run == "50k") file.path(D50,"c2_run_m50000.csv") else file.path(SD,"c2_run.csv")
  z <- read.csv(csv, stringsAsFactors = FALSE); stopifnot(nrow(z) == 36L)
  for (i in seq_len(nrow(z))) {
    f <- file.path(dir, sprintf("c2_par_S%d_r%d_%s_t%d.rds",
                                as.integer(z[["S"]][i]), as.integer(z[["r"]][i]),
                                z[["variant"]][i], as.integer(z[["start"]][i])))
    if (!file.exists(f)) { say("НЕТ ФАЙЛА: ", basename(f)); next }
    P <- readRDS(f)
    for (st in c("t","pc","py")) {
      col <- switch(st, t = 3L, pc = 2L, py = 1L)
      e <- trip(P[, col])
      old <- switch(st, t = z[["ess_t"]][i], pc = z[["ess_pc"]][i], py = NA_real_)
      k <- k + 1L
      rows[[k]] <- data.frame(run=run, S=z[["S"]][i], r=z[["r"]][i],
                              variant=z[["variant"]][i], start=z[["start"]][i], stat=st, n=nrow(P),
                              ess_mcmcse=old, ess_basic=e[["basic"]], ess_bulk=e[["bulk"]],
                              ess_tail=e[["tail"]], stringsAsFactors=FALSE)
    }
  }
}
D <- do.call(rbind, rows)
write.csv(D, file.path(SD,"ess_recount.csv"), row.names=FALSE)
say("Строк: ", nrow(D), " (ожидаю 216 = 2 × 36 × 3)")

a <- D[D[["run"]]=="200k" & D[["S"]]==20 & D[["r"]]==2 &
         D[["variant"]]=="V2" & D[["start"]]==300 & D[["stat"]]=="t", ]
say("\n── Якорь S20 r2 V2 t300 (200k), t ──")
say("basic ", round(a[["ess_basic"]],4), " (ожидаю 1002.2973)")
say("bulk  ", round(a[["ess_bulk"]],4),  " (ожидаю 864.7697)")
say("tail  ", round(a[["ess_tail"]],4),  " (ожидаю 1279.0153)")

say("\n── К1: ESS(t) ──")
for (run in c("50k","200k")) {
  s <- D[D[["run"]]==run & D[["stat"]]=="t", ]
  say(run, ": цепей ", nrow(s),
      "; mcmcse<400: ", sum(s[["ess_mcmcse"]] < 400),
      "; basic<400: ", sum(s[["ess_basic"]] < 400, na.rm=TRUE),
      "; bulk<400: ",  sum(s[["ess_bulk"]]  < 400, na.rm=TRUE),
      "; tail<400: ",  sum(s[["ess_tail"]]  < 400, na.rm=TRUE),
      "; tail NA: ",   sum(is.na(s[["ess_tail"]])))
  say("   bulk: min ", round(min(s[["ess_bulk"]], na.rm=TRUE)),
      "; медиана ", round(median(s[["ess_bulk"]], na.rm=TRUE)),
      "; max ", round(max(s[["ess_bulk"]], na.rm=TRUE)))
  bad <- s[which(s[["ess_bulk"]] < 400), ]
  if (nrow(bad)) for (i in seq_len(nrow(bad)))
    say("   ФЛАГ bulk: S", bad[["S"]][i], " r", bad[["r"]][i], " ",
        bad[["variant"]][i], " t", bad[["start"]][i], " = ", round(bad[["ess_bulk"]][i],1))
}
nat <- D[D[["stat"]]=="t" & is.na(D[["ess_tail"]]), ]
if (nrow(nat)) {
  say("\n── Вырожденный tail у t (структурно, не провал) ──")
  for (i in seq_len(nrow(nat)))
    say("   ", nat[["run"]][i], " S", nat[["S"]][i], " r", nat[["r"]][i],
        " ", nat[["variant"]][i], " t", nat[["start"]][i])
}
say("\n── Отношение к mcmcse (t) ──")
s <- D[D[["stat"]]=="t" & is.finite(D[["ess_mcmcse"]]) & D[["ess_mcmcse"]] > 0, ]
for (nm in c("ess_basic","ess_bulk","ess_tail")) {
  v <- s[[nm]] / s[["ess_mcmcse"]]; v <- v[is.finite(v)]
  say(nm, ": медиана ", round(median(v),3), "; диапазон ",
      round(min(v),3), "–", round(max(v),3))
}

say("\n── B. Bosmina (800 деревьев) ──")
for (fn in c("tree_stats.csv","clusters_by_threshold.csv")) {
  f <- file.path(BD, fn)
  if (!file.exists(f)) { say(fn, " не найден"); next }
  Z <- read.csv(f, check.names = FALSE)
  say(fn, ": ", nrow(Z), " строк; колонки: ", paste(names(Z), collapse=", "))
  for (j in seq_len(ncol(Z))) {
    e <- trip(Z[[j]])
    say(sprintf("  %-18s basic %7.1f  bulk %7.1f  tail %7.1f",
                names(Z)[j], e[["basic"]], e[["bulk"]], e[["tail"]]))
  }
}
say("Готово: ", format(Sys.time()))