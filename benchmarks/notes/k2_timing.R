## ══ К2 · Шаг 6: ротационный A/B-тайминг с канарейкой ══
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO,"benchmarks","notes"); BM <- file.path(REPO,"benchmarks","bosmina")
BD <- file.path(REPO,"benchmarks","baseline")
L <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); L <<- c(L,s) }
say("К2 тайминги | bGMYC4 ", as.character(packageVersion("bGMYC4")), " | ", format(Sys.time()))

data(east10, package="bGMYC4")
mcc <- readRDS(file.path(BM,"mcc_comparison.rds"))
fx <- list(
  list(tr=east10[[1]], label="east10-215", sc=readRDS(file.path(BD,"B1_east10.rds"))[["meta"]][["scale"]]),
  list(tr=readRDS(file.path(BM,"mcc_collapsed.rds")), label="MCC-220", sc=mcc[["scale_col"]]),
  list(tr=readRDS(file.path(BM,"mcc_full.rds")),      label="MCC-601", sc=mcc[["scale_full"]]))

Mc <- matrix(as.double(seq_len(40000)), 200, 200)
canary <- function() system.time(for (i in 1:300) crossprod(Mc))[["elapsed"]]

bench <- function(tr, label, sc, cycles=5L) {
  d0 <- bgmyc.dataprep(tr)
  run <- function(lik) {
    d <- d0; d[[".fastcache"]] <- new.env(parent=emptyenv()); set.seed(42)
    system.time(suppressMessages(bgmyc.gibbs(d, m=50000, burnin=5000, thinning=50,
                                             py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=tr$Nnode, scale=sc,
                                             start=c(0.3,1,20), likelihood=lik, prior=bgmyc.prior)))[["elapsed"]]
  }
  invisible(run(bgmyc.lik)); invisible(run(bgmyc.lik_fast))   # прогрев — в отброс
  tt <- matrix(NA_real_, cycles, 2, dimnames=list(NULL,c("A","B"))); cn <- numeric(cycles)
  for (k in seq_len(cycles)) {
    ord <- if (k %% 2L == 1L) c("A","B") else c("B","A")
    invisible(gc()); cn[k] <- canary()
    for (nm in ord) { invisible(gc())
      tt[k,nm] <- run(if (nm=="A") bgmyc.lik else bgmyc.lik_fast) }
    say(label," цикл ",k,": канарейка ",round(cn[k],3),
        " | A ",round(tt[k,"A"],2)," B ",round(tt[k,"B"],2),
        " | B/A ",round(tt[k,"B"]/tt[k,"A"],3))
  }
  med <- apply(tt,2,median); ratio <- tt[,"B"]/tt[,"A"]
  list(tree=label, tt=tt, cn=cn, med=med, med_ratio=median(ratio),
       ratio_med=med[["B"]]/med[["A"]], spread=max(cn)/min(cn))
}

tres <- lapply(fx, function(f) bench(f[["tr"]], f[["label"]], f[["sc"]]))
lines <- c("# К2 тайминги A/B (gibbs-уровень; ротация, канарейка)",
           paste("bGMYC4", as.character(packageVersion("bGMYC4")), "|", format(Sys.time())),
           "A = bgmyc.lik, B = bgmyc.lik_fast. m=50000, burnin=5000, thinning=50, seed 42, start c(0.3,1,20).",
           "Прогрев в отброс; 5 циклов AB/BA; gc перед плечом; канарейка 300×crossprod 200×200.","")
for (r in tres) {
  lines <- c(lines, paste0("## ", r[["tree"]]),
             sprintf("медианы с: A %.2f | B %.2f", r[["med"]][["A"]], r[["med"]][["B"]]),
             sprintf("B/A: медиана отношений %.3f | отношение медиан %.3f", r[["med_ratio"]], r[["ratio_med"]]),
             sprintf("канарейка: %.3f–%.3f с (разброс %.2fx)%s", min(r[["cn"]]), max(r[["cn"]]), r[["spread"]],
                     if (r[["spread"]]>1.5) "  ТРЕВОГА >1.5x — повторить/стоп" else ""),
             "по циклам (A / B):",
             apply(r[["tt"]],1,function(z) paste(sprintf("%.2f",z),collapse=" / ")), "")
}
writeLines(lines, file.path(BN,"perf_k2_timing.md"), useBytes=TRUE)
writeLines(L, file.path(BN,"k2_timing_console.txt"), useBytes=TRUE)
saveRDS(tres, file.path(BM,"local_k2_timing.rds"))
say("Готово. Заметка: benchmarks/notes/perf_k2_timing.md")