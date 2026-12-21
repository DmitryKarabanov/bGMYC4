## G: вторая половина решения — память dataprep + потолок выигрыша по объёму
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina")
fx <- readRDS(file.path(BM, "local_k3_fixtures.rds"))
L <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); L <<- c(L, s) }
mb <- function(x) as.numeric(object.size(x)) / 1024^2
say("# G: память dataprep (время собрано в К3, perf_k3_timing*.md)")
say("bGMYC4 ", as.character(packageVersion("bGMYC4")), " | ", format(Sys.time()))
for (nm in names(fx)) {
  o <- fx[[nm]][["obj"]]
  multi <- inherits(o, "multibgmyc")
  tr <- if (multi) o[[1]][["tree"]] else o[["tree"]]
  P  <- if (multi) o[[1]][["par"]]  else o[["par"]]
  gc(reset = TRUE, full = TRUE)
  d <- bgmyc.dataprep(tr)
  g <- gc(full = TRUE); peak <- sum(g[, 6])   # колонка 6 = max used, (Mb)
  need <- sort(unique(as.integer(P[, 3]))); allidx <- seq_along(d[["list.i.mat"]])
  nel <- function(lst, idx) sum(vapply(idx, function(i) {
    m <- lst[[i]]; if (is.null(m)) 0 else prod(dim(m)) }, numeric(1)))
  szl <- function(lst, idx) sum(vapply(idx, function(i)
    as.numeric(object.size(lst[[i]])), numeric(1))) / 1024^2
  need_mb <- szl(d[["list.i.mat"]], need) + szl(d[["list.s.nod"]], need) +
    szl(d[["n"]], need) + szl(d[["mrca.nodes"]], need) + szl(d[["nod.types"]], need)
  ca <- nel(d[["list.i.mat"]], allidx); cn <- nel(d[["list.i.mat"]], need)
  say(nm, ": типсов ", length(tr[["tip.label"]]),
      " | порогов нужно/всего ", length(need), "/", tr$Nnode,
      " | prep полный ", round(mb(d), 1), " МБ | только нужные ", round(need_mb, 1), " МБ",
      " | доля элементов ", round(cn / ca, 3),
      " | пик heap ", round(peak, 0), " МБ",
      " | 800 деревьев полных ", round(mb(d) * 800 / 1024, 1), " ГБ")
}
say("Примечание: доля элементов — прокси стоимости (стоимость порога растёт с n),")
say("поэтому это оценка потолка G сверху, а не обещание ускорения.")
writeLines(L, file.path(BN, "g_memory_probe.md"), useBytes = TRUE)