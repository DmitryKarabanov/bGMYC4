REPO <- "C:/GEN/bGMYC4"; BM <- file.path(REPO,"benchmarks","bosmina"); BN <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
say <- function(...) { cat(...,"\n"); flush.console() }
A <- readRDS(file.path(BM, "local_k1b3_A_likfast.rds"))
clone_A <- function(cap) {
  E <- new.env(parent = parent.env(A))
  for (nm in ls(A, all.names = TRUE)) assign(nm, get(nm, envir = A), envir = E)
  E$.FAST_CAP <- as.integer(cap)
  for (nm in c(".fast_build", ".fast_tab", "lik_fast")) environment(E[[nm]]) <- E
  E
}
arms <- list(cap4 = clone_A(4L)$lik_fast, cap10 = clone_A(10L)$lik_fast, cap20 = clone_A(20L)$lik_fast)
Mc <- matrix(as.double(seq_len(40000)), 200, 200)          # канарейка: без RNG, детерминирована
canary <- function() system.time(for (i in 1:300) crossprod(Mc))[["elapsed"]]

bench <- function(tr, label, sc, cycles = 5L) {
  d0 <- bgmyc.dataprep(tr)
  run <- function(lik) {
    d <- d0; d$.fastcache <- new.env(parent = emptyenv()); set.seed(42)
    system.time(suppressMessages(bgmyc.gibbs(d, m = 50000, burnin = 5000, thinning = 50,
                                             py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr$Nnode, scale = sc,
                                             start = c(0.3, 1, 20), likelihood = lik, prior = bgmyc.prior)))[["elapsed"]]
  }
  invisible(lapply(arms, run))                              # прогрев — в отброс
  tt <- matrix(NA_real_, cycles, 3, dimnames = list(NULL, names(arms))); cn <- numeric(cycles)
  for (k in seq_len(cycles)) {
    ord <- names(arms)[((seq_along(arms) - 1L + (k - 1L)) %% 3L) + 1L]
    invisible(gc()); cn[k] <- canary()
    for (nm in ord) { invisible(gc()); tt[k, nm] <- run(arms[[nm]]) }
    say(label, " цикл ", k, ": канарейка ", round(cn[k], 3), " | ",
        paste(sprintf("%s %.2f", colnames(tt), tt[k, ]), collapse = "  "))
  }
  med <- apply(tt, 2, median)
  r20 <- tt[, "cap20"] / tt[, "cap10"]; r4 <- tt[, "cap4"] / tt[, "cap10"]
  say("  медианы: ", paste(sprintf("%s %.2f", names(med), med), collapse = "  "))
  say("  cap20/cap10: медиана отношений ", round(median(r20), 3),
      " | отношение медиан ", round(med[["cap20"]] / med[["cap10"]], 3),
      " | хуже в ", sum(r20 > 1), "/", cycles)
  say("  cap4/cap10:  медиана отношений ", round(median(r4), 3), " | хуже в ", sum(r4 > 1), "/", cycles)
  say("  канарейка: min ", round(min(cn), 3), " max ", round(max(cn), 3), " разброс ", round(max(cn)/min(cn), 2), "x")
  list(tree = label, tt = tt, cn = cn, med = med, r20 = r20, r4 = r4)
}
data(east10, package = "bGMYC4")
res <- list(bench(east10[[1]], "east10-1", c(3.410213417155656, 4.273916906120883, 10.818436474120736)))
f220 <- file.path(BM, "mcc_collapsed.rds")
if (file.exists(f220)) res[[length(res)+1L]] <- bench(readRDS(f220), "MCC-220",
                                                      c(3.1250226829, 6.5613566086, 13.7804615561))
saveRDS(res, file.path(BM, "local_k1b3_decisive.rds"))
lines <- c("# К1b-3 решающий A/B на малых деревьях (18.12.2026)",
           "Свежая сессия. Старый код, клоны cap4/cap10/cap20. m=50000, seed 42, scale по набору.",
           "Прогрев в отброс, ротация, gc, 5 циклов; канарейка — детерминированный crossprod-цикл без RNG.")
for (r in res) lines <- c(lines, "", sprintf("## %s", r$tree),
                          sprintf("медианы с: %s", paste(sprintf("%s %.2f", names(r$med), r$med), collapse = " / ")),
                          sprintf("cap20/cap10: медиана отношений %.3f | отношение медиан %.3f | хуже в %d/%d",
                                  median(r$r20), r$med[["cap20"]]/r$med[["cap10"]], sum(r$r20 > 1), length(r$r20)),
                          sprintf("cap4/cap10: медиана отношений %.3f | хуже в %d/%d", median(r$r4), sum(r$r4 > 1), length(r$r4)),
                          sprintf("канарейка: %.3f–%.3f с (разброс %.2fx)", min(r$cn), max(r$cn), max(r$cn)/min(r$cn)),
                          "по циклам (cap4 / cap10 / cap20):",
                          apply(r$tt, 1, function(z) paste(sprintf("%.2f", z), collapse = " / ")))
writeLines(lines, file.path(BN, "perf_k1b3_decisive.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_decisive.md")