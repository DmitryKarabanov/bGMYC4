## К3 · тайминги checkrates A/B (описательные, не гейт)
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina")
E2 <- readRDS(file.path(BM, "local_k3_A_checkrates.rds"))
fx <- readRDS(file.path(BM, "local_k3_fixtures.rds")); stopifnot(length(fx) == 4L)
L <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); L <<- c(L, s) }
tm <- function(expr) system.time(invisible(expr))[["elapsed"]]
canary <- function() { m <- matrix(seq_len(40000) / 40000, 200, 200)
tm({ for (i in 1:300) invisible(crossprod(m)) }) }
say("# К3 тайминги A/B (предрегистрация perf_k3_design.md)")
say("bGMYC4 ", as.character(packageVersion("bGMYC4")), " | ", format(Sys.time()))
say("A = замороженный старый checkrates; B = новый установленный. Прогрев в отброс;")
say("5 циклов AB/BA; gc перед плечом; канарейка 300x crossprod 200x200 (без RNG).")
res <- list()
for (nm in names(fx)) {
  o <- fx[[nm]][["obj"]]; single <- inherits(o, "singlebgmyc")
  invisible(suppressMessages(E2$checkrates(o))); invisible(suppressMessages(checkrates(o)))
  ta <- tb <- td <- tc <- numeric(5)
  for (k in 1:5) {
    if (k %% 2 == 1) {
      gc(); ta[k] <- tm(suppressMessages(E2$checkrates(o)))
      gc(); tb[k] <- tm(suppressMessages(checkrates(o)))
    } else {
      gc(); tb[k] <- tm(suppressMessages(checkrates(o)))
      gc(); ta[k] <- tm(suppressMessages(E2$checkrates(o)))
    }
    if (single) { d <- bgmyc.dataprep(o[["tree"]]); gc(); td[k] <- tm(suppressMessages(checkrates(o, dat = d))) }
    tc[k] <- canary()
  }
  trs <- if (inherits(o, "multibgmyc")) lapply(seq_along(o), function(i) o[[i]][["tree"]]) else list(o[["tree"]])
  tdp <- tm(invisible(lapply(trs, bgmyc.dataprep)))
  res[[nm]] <- list(a = ta, b = tb, d = if (single) td else NULL, c = tc, tdp = tdp, single = single)
  say("## ", nm, ": A ", round(median(ta), 2), " с | B ", round(median(tb), 2),
      " с | B/A ", round(median(tb / ta), 3), " | ускорение ", round(median(ta) / median(tb), 2), "x",
      if (single) paste0(" | B(dat=) ", round(median(td), 2), " с (", round(median(ta) / median(td), 2), "x)") else "",
      " | dataprep всех деревьев ", round(tdp, 2), " с (", round(100 * tdp / median(tb), 0), "% от B)",
      " | канарейка ", round(min(tc), 3), "-", round(max(tc), 3), " с (", round(max(tc) / min(tc), 2), "x)",
      if (max(tc) / min(tc) > 1.5) "  ТРЕВОГА >1.5x — один повтор на тихой машине" else "")
}
say("## по циклам (A / B / канарейка)")
for (nm in names(res)) { r <- res[[nm]]
for (k in 1:5) say(nm, " ", k, ": ", round(r$a[k], 2), " / ", round(r$b[k], 2),
                   if (!is.null(r$d)) paste0(" / dat ", round(r$d[k], 2)) else "",
                   " / ", round(r$c[k], 3)) }
writeLines(L, file.path(BN, "perf_k3_timing.md"), useBytes = TRUE)