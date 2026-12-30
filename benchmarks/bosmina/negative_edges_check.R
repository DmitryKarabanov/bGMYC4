# 2.2c-ii: отрицательные внутренние ветви MCC + влияние вложенных MRCA на ответ.
# Без MCMC, пакет не меняется. Лог публичный, без меток типсов.
REPO <- "C:/GEN/bGMYC4"; BOS <- file.path(REPO, "benchmarks", "bosmina")
LOG <- file.path(BOS, "negative_edges_check.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
  writeLines(out, LOG, useBytes = TRUE) }
suppressPackageStartupMessages({ library(ape); library(bGMYC4) })
options(warnPartialMatchDollar = TRUE)
say("2.2c-ii старт: ", format(Sys.time()))

chk <- function(tr, name) {
  n <- length(tr$tip.label); el <- tr$edge.length; neg <- which(el < 0)
  say(sprintf("%-16s рёбер %d | min %.4g | отрицательных %d (терминальных %d)",
              name, length(el), min(el), length(neg), sum(tr$edge[neg, 2] <= n)))
  if (length(neg)) {
    e <- tr$edge[neg, , drop = FALSE]
    dep <- ape::node.depth.edgelength(tr); H <- max(dep[1:n])
    df <- data.frame(parent = e[,1], child = e[,2], length = round(el[neg], 4),
                     height_parent = round(H - dep[e[,1]], 3),
                     height_child = round(H - dep[e[,2]], 3))
    say(paste(capture.output(print(df, row.names = FALSE)), collapse = "\n"))
  }
}
tr <- readRDS(file.path(BOS, "mcc_full.rds"))
chk(tr, "mcc_full")
chk(readRDS(file.path(BOS, "mcc_collapsed.rds")), "mcc_collapsed")
trs <- readRDS(file.path(BOS, "trees_collapsed_800.rds"))
chk(trs[[1]], "pool_1"); chk(trs[[400]], "pool_400")
data(east10, package = "bGMYC4"); chk(east10[[1]], "east10_1")

say("\n── влияние вложенных MRCA на ответ MCC-601 ──")
n <- length(tr$tip.label); N <- n + tr$Nnode
d <- bgmyc.dataprep(tr)
pa <- integer(N); pa[tr$edge[,2]] <- tr$edge[,1]
desc <- vector("list", N)
for (i in seq_len(n)) { v <- pa[i]; while (v > 0) { desc[[v]] <- c(desc[[v]], i); v <- pa[v] } }
ts <- 2:tr$Nnode
nested <- vapply(ts, function(t) {
  cl <- lapply(n + d$mrca.nodes[[t]], function(v) desc[[v]]); anyDuplicated(unlist(cl)) > 0
}, logical(1))
bt <- -ape::branching.times(tr); bt[bt > -1e-6] <- -1e-6; cut <- -sort(bt)[ts]
say("вложенных порогов: ", sum(nested), " | t: ", paste(range(ts[nested]), collapse = ".."),
    " | разрез, млн лет: ", round(min(cut[nested]), 4), "..", round(max(cut[nested]), 4))
tvec <- readRDS(file.path(REPO, "benchmarks", "baseline", "B2_MCC_601.rds"))$par[, 3]
say("апостериор t: mean ", round(mean(tvec), 2), " | 2.5/50/97.5: ",
    paste(quantile(tvec, c(.025, .5, .975)), collapse = "/"), " | max ", max(tvec))
say("выборок на вложенных порогах: ", sum(tvec %in% ts[nested]), " из ", length(tvec),
    " = ", round(mean(tvec %in% ts[nested]), 5))
say("ГОТОВО: ", format(Sys.time()))