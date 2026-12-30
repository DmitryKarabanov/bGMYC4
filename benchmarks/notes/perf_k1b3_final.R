REPO <- "C:/GEN/bGMYC4"; BM <- file.path(REPO,"benchmarks","bosmina"); BN <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE); suppressPackageStartupMessages(library(bGMYC4))
say <- function(...) { cat(...,"\n"); flush.console() }
A <- readRDS(file.path(BM, "local_k1b3_A_likfast.rds"))
stopifnot(A$.FAST_CAP == 10L, bGMYC4:::.FAST_CAP == 20L)
arms <- list(A = A$lik_fast, B10 = bGMYC4::bgmyc.lik_fast, B20 = bGMYC4::bgmyc.lik_fast)
capof <- c(A = NA, B10 = 10, B20 = 20)
bench <- function(tr, label, sc, cycles = 3L) {
  d0 <- bgmyc.dataprep(tr)
  run <- function(nm) {
    op <- if (is.na(capof[[nm]])) NULL else options(bgmyc.fast_cap = capof[[nm]])
    on.exit(if (!is.null(op)) options(op), add = TRUE)
    d <- d0; d$.fastcache <- new.env(parent = emptyenv()); set.seed(42)
    el <- system.time(r <- suppressMessages(bgmyc.gibbs(d, m = 50000, burnin = 5000, thinning = 50,
                                                        py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr$Nnode, scale = sc,
                                                        start = c(0.3, 1, 20), likelihood = arms[[nm]], prior = bgmyc.prior)))[["elapsed"]]
    list(el = el, par = r[["par"]], acc = r[["accept"]], mb = bGMYC4:::.cache_bytes(d$.fastcache)/1048576)
  }
  w <- lapply(names(arms), run); names(w) <- names(arms)
  g <- c(par = identical(w$A$par[,1:3], w$B10$par[,1:3]) && identical(w$A$par[,1:3], w$B20$par[,1:3]),
         accept = identical(w$A$acc, w$B10$acc) && identical(w$A$acc, w$B20$acc),
         logpost = max(abs(w$A$par[,4] - w$B20$par[,4])) <= 1e-12)
  print(g); stopifnot(all(g))
  tt <- matrix(NA_real_, cycles, 3, dimnames = list(NULL, names(arms)))
  for (k in seq_len(cycles)) {
    ord <- names(arms)[((seq_along(arms)-1L+(k-1L)) %% 3L)+1L]
    for (nm in ord) { invisible(gc()); tt[k, nm] <- run(nm)$el }
  }
  med <- apply(tt, 2, median)
  say(label, " | ", paste(sprintf("%s %.2f", names(med), med), collapse="  "),
      " | потолок B10/A ", round(med[["B10"]]/med[["A"]], 3),
      " | итог B20/A ", round(med[["B20"]]/med[["A"]], 3),
      " | кэш B20 ", round(w$B20$mb, 2), " МБ")
  data.frame(tree = label, A = med[["A"]], B10 = med[["B10"]], B20 = med[["B20"]],
             overhead = med[["B10"]]/med[["A"]], net = med[["B20"]]/med[["A"]], mb = w$B20$mb)
}
data(east10, package = "bGMYC4")
res <- list(bench(east10[[1]], "east10-215", c(3.410213417155656, 4.273916906120883, 10.818436474120736)))
f220 <- file.path(BM,"mcc_collapsed.rds"); f601 <- file.path(BM,"mcc_full.rds")
if (file.exists(f220)) res[[length(res)+1L]] <- bench(readRDS(f220), "MCC-220", c(3.1250226829, 6.5613566086, 13.7804615561))
if (file.exists(f601)) res[[length(res)+1L]] <- bench(readRDS(f601), "MCC-601", c(1.0007751753, 62.1280378156, 10.8184364741))
tab <- do.call(rbind, res); saveRDS(tab, file.path(BM, "local_k1b3_final_ab.rds"))
writeLines(c("# К1b-3 финальный A/B: кап20 + дешёвый потолок, без H4 (18.12.2026)",
             "A = замороженный старый (кап10); B10 = новый с options(bgmyc.fast_cap=10) (изоляция накладной цены); B20 = новый дефолт.",
             "m=50000, burnin=5000, thinning=50, seed 42, scale по набору; прогрев в отброс, ротация, gc, 3 цикла.",
             "", apply(tab, 1, function(z) sprintf("%s: A %.2f | B10 %.2f | B20 %.2f | потолок %.3f | итог %.3f | кэш %.2f МБ",
                                                   z[["tree"]], as.numeric(z[["A"]]), as.numeric(z[["B10"]]), as.numeric(z[["B20"]]),
                                                   as.numeric(z[["overhead"]]), as.numeric(z[["net"]]), as.numeric(z[["mb"]])))),
           file.path(BN, "perf_k1b3_final.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_final.md")