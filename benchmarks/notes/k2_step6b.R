## ══ К2 · Шаг 6b: пересборка заметки гейтов + повтор MCC-601 тайминга ══
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO,"benchmarks","notes"); BM <- file.path(REPO,"benchmarks","bosmina")
BD <- file.path(REPO,"benchmarks","baseline")
L <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); L <<- c(L,s) }

## (1) Пересборка perf_k2_gates.md из правильного RDS
gres <- readRDS(file.path(BM,"local_k2_gates.rds"))
stopifnot(length(gres)==4L, all(lengths(lapply(gres,`[[`,"g"))==8L))
g9 <- any(readLines(file.path(BD,"guard_default.txt"))=="ALL: TRUE")
gv <- unlist(lapply(gres,function(r) c(r[["g"]],r[["g11"]])),use.names=FALSE)
all_ok <- all(gv) && g9
lines <- c("# К2 гейты (протокол B; предрегистрация perf_k2_design.md)",
           paste("bGMYC4", as.character(packageVersion("bGMYC4")), "|", format(Sys.time())),
           "Плечи: A = явный bgmyc.lik; B = умолчание (без likelihood). seed 42.","")
for (r in gres) {
  lines <- c(lines, paste0("## ", r[["nm"]]),
             paste(names(r[["g"]]), r[["g"]], collapse=" | "),
             sprintf("max|dlogpost| = %.3e (<= 1e-12)", r[["dlog"]]),
             paste("G11 (A == слепок):", paste(names(r[["g11"]]), r[["g11"]], collapse=" ")),
             sprintf("время с: A %.1f | B %.1f (сквозное наблюдение, не ротация)", r[["tA"]], r[["tB"]]))
  if (!is.null(r[["extra"]])) lines <- c(lines, r[["extra"]])
  lines <- c(lines,"")
}
lines <- c(lines, paste("G9 guard_default ALL TRUE:", g9),
           "G10 test_local: FAIL 0 | WARN 0 | SKIP 0 | PASS 1649",
           paste("ИТОГ:", if(all_ok) "ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ" else "ЕСТЬ ОТКАЗ — СТОП"))
writeLines(lines, file.path(BN,"perf_k2_gates.md"), useBytes=TRUE)
say("Заметка гейтов пересобрана. ИТОГ: ", if(all_ok) "ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ" else "ОТКАЗ")

## (2) Повтор MCC-601 тайминга
Mc <- matrix(as.double(seq_len(40000)), 200, 200)
canary <- function() system.time(for (i in 1:300) crossprod(Mc))[["elapsed"]]
idle <- replicate(5, canary())
say("Проверка тишины (5 канареек): ", paste(round(idle,3),collapse=" / "),
    " | разброс ", round(max(idle)/min(idle),2), "x",
    if (max(idle)/min(idle) > 1.5) "  машина шумная — подожди/закрой приложения" else "  ок")

tr <- readRDS(file.path(BM,"mcc_full.rds")); sc <- readRDS(file.path(BM,"mcc_comparison.rds"))[["scale_full"]]
d0 <- bgmyc.dataprep(tr)
run <- function(lik) {
  d <- d0; d[[".fastcache"]] <- new.env(parent=emptyenv()); set.seed(42)
  system.time(suppressMessages(bgmyc.gibbs(d, m=50000, burnin=5000, thinning=50,
                                           py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=tr$Nnode, scale=sc,
                                           start=c(0.3,1,20), likelihood=lik, prior=bgmyc.prior)))[["elapsed"]]
}
invisible(run(bgmyc.lik)); invisible(run(bgmyc.lik_fast))   # прогрев в отброс
cycles <- 5L
tt <- matrix(NA_real_, cycles, 2, dimnames=list(NULL,c("A","B"))); cn <- numeric(cycles)
for (k in seq_len(cycles)) {
  ord <- if (k %% 2L == 1L) c("A","B") else c("B","A")
  invisible(gc()); cn[k] <- canary()
  for (nm in ord) { invisible(gc()); tt[k,nm] <- run(if (nm=="A") bgmyc.lik else bgmyc.lik_fast) }
  say("MCC-601 цикл ",k,": канарейка ",round(cn[k],3),
      " | A ",round(tt[k,"A"],2)," B ",round(tt[k,"B"],2)," | B/A ",round(tt[k,"B"]/tt[k,"A"],3))
}
med <- apply(tt,2,median); ratio <- tt[,"B"]/tt[,"A"]; spread <- max(cn)/min(cn)
say("MCC-601 повтор: медианы A ",round(med[["A"]],2)," B ",round(med[["B"]],2),
    " | B/A медиана ",round(median(ratio),3)," | канарейка разброс ",round(spread,2),"x",
    if (spread>1.5) "  ТРЕВОГА — фиксируем нестабильность" else "  ок")
rep <- list(tt=tt, cn=cn, med=med, ratio=ratio, spread=spread)
saveRDS(rep, file.path(BM,"local_k2_timing601_repeat.rds"))
writeLines(c("# К2 MCC-601 повтор тайминга (канарейка сработала в первом прогоне)",
             paste("bGMYC4", as.character(packageVersion("bGMYC4")), "|", format(Sys.time())),
             sprintf("медианы с: A %.2f | B %.2f", med[["A"]], med[["B"]]),
             sprintf("B/A: медиана отношений %.3f | отношение медиан %.3f", median(ratio), med[["B"]]/med[["A"]]),
             sprintf("канарейка: %.3f–%.3f с (разброс %.2fx)%s", min(cn), max(cn), spread,
                     if (spread>1.5) "  ТРЕВОГА >1.5x" else ""),
             "по циклам (A / B):",
             apply(tt,1,function(z) paste(sprintf("%.2f",z),collapse=" / "))),
           file.path(BN,"perf_k2_timing601_repeat.md"), useBytes=TRUE)
say("Готово. Заметки: perf_k2_gates.md (пересобрана), perf_k2_timing601_repeat.md")