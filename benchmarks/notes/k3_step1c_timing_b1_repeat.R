## К3 · повтор блока B1_east10 (канарейка 2.52x > 1.5x в первом блоке)
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina")
E2 <- readRDS(file.path(BM, "local_k3_A_checkrates.rds"))
fx <- readRDS(file.path(BM, "local_k3_fixtures.rds"))
nm <- "B1_east10"; o <- fx[[nm]][["obj"]]
L <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); L <<- c(L, s) }
tm <- function(expr) system.time(invisible(expr))[["elapsed"]]
canary <- function() { m <- matrix(seq_len(40000) / 40000, 200, 200)
tm({ for (i in 1:300) invisible(crossprod(m)) }) }
say("# К3 повтор тайминга B1_east10 (канарейка сработала в первом блоке)")
say("bGMYC4 ", as.character(packageVersion("bGMYC4")), " | ", format(Sys.time()))
say("Протокол тот же: прогрев в отброс; 5 циклов AB/BA; gc перед плечом; канарейка 300x crossprod 200x200.")
invisible(suppressMessages(E2$checkrates(o))); invisible(suppressMessages(checkrates(o)))
ta <- tb <- tc <- numeric(5)
for (k in 1:5) {
  if (k %% 2 == 1) {
    gc(); ta[k] <- tm(suppressMessages(E2$checkrates(o)))
    gc(); tb[k] <- tm(suppressMessages(checkrates(o)))
  } else {
    gc(); tb[k] <- tm(suppressMessages(checkrates(o)))
    gc(); ta[k] <- tm(suppressMessages(E2$checkrates(o)))
  }
  tc[k] <- canary()
}
trs <- lapply(seq_along(o), function(i) o[[i]][["tree"]])
tdp <- tm(invisible(lapply(trs, bgmyc.dataprep)))
sp <- max(tc) / min(tc)
say("медианы с: A ", round(median(ta), 2), " | B ", round(median(tb), 2))
say("B/A: медиана отношений ", round(median(tb / ta), 3),
    " | отношение медиан ", round(median(tb) / median(ta), 3),
    " | ускорение ", round(median(ta) / median(tb), 2), "x")
say("dataprep всех деревьев ", round(tdp, 2), " с (", round(100 * tdp / median(tb), 0), "% от B)")
say("канарейка: ", round(min(tc), 3), "-", round(max(tc), 3), " с (разброс ", round(sp, 2), "x)",
    if (sp > 1.5) "  ТРЕВОГА снова >1.5x — стоп, решение автора" else "  в норме")
say("по циклам (A / B / канарейка):")
for (k in 1:5) say("  ", k, ": ", round(ta[k], 2), " / ", round(tb[k], 2), " / ", round(tc[k], 3))
writeLines(L, file.path(BN, "perf_k3_timing_b1_repeat.md"), useBytes = TRUE)