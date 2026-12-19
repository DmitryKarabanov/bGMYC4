# 2.2c: кратность по КАНОНИЧЕСКОМУ разбиению; устойчиво к вложенным MRCA.
suppressPackageStartupMessages({ library(ape); library(bGMYC4) })
BOS <- "C:/GEN/bGMYC4/benchmarks/bosmina"
LOG <- file.path(BOS, "step22c.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.2c старт: ", format(Sys.time()))

tip_desc <- function(tr) {
  n <- length(tr$tip.label); N <- n + tr$Nnode
  pa <- integer(N); pa[tr$edge[, 2]] <- tr$edge[, 1]
  d <- vector("list", N)
  for (i in seq_len(n)) { v <- pa[i]; while (v > 0) { d[[v]] <- c(d[[v]], i); v <- pa[v] } }
  d
}

canon <- function(tr, name) {
  n <- length(tr$tip.label); N <- n + tr$Nnode
  d <- bgmyc.dataprep(tr); desc <- tip_desc(tr)
  pa <- integer(N); pa[tr$edge[, 2]] <- tr$edge[, 1]
  bt <- ape::branching.times(tr)
  eq <- 0L; inv <- 0L; worst <- 0
  for (v in (n + 1):N) {
    p <- pa[v]
    if (p <= n) next                      # корень: родителя нет
    if (bt[p - n] == bt[v - n]) {
      eq <- eq + 1L
    } else if (bt[p - n] < bt[v - n]) {   # родитель МОЛОЖЕ ребёнка = инверсия
      inv <- inv + 1L
      worst <- max(worst, bt[v - n] - bt[p - n])
    }
  }
  ts <- 2:tr$Nnode
  keys <- character(length(ts)); ncl <- integer(length(ts))
  partial <- 0L; nested <- 0L
  for (j in seq_along(ts)) {
    cl <- lapply(n + d$mrca.nodes[[ts[j]]], function(v) desc[[v]])
    best <- integer(n); bsz <- integer(n)
    for (k in seq_along(cl)) { z <- cl[[k]]; s <- length(z)
    upd <- z[bsz[z] < s]; best[upd] <- k; bsz[upd] <- s }
    cov <- which(best > 0); mk <- unique(best[cov])
    if (sum(lengths(cl)[mk]) != length(cov)) partial <- partial + 1L
    if (length(cov) && anyDuplicated(unlist(cl))) nested <- nested + 1L
    map <- integer(length(cl)); lab <- integer(n); nxt <- 0L
    for (i in seq_len(n)) {
      if (best[i] > 0) { k <- best[i]
      if (map[k] == 0L) { nxt <- nxt + 1L; map[k] <- nxt }
      lab[i] <- map[k]
      } else { nxt <- nxt + 1L; lab[i] <- nxt } }
    keys[j] <- paste(lab, collapse = ","); ncl[j] <- nxt
  }
  tb <- table(keys); m <- as.integer(tb[keys])
  say(sprintf("%-16s порогов %d | разбиений %d | max_mult %d | вложенных %d | ЧАСТИЧНЫХ %d",
              name, length(ts), length(tb), max(m), nested, partial))
  say(sprintf("   bt: равенств %d | инверсий (родитель моложе ребёнка) %d (макс %.3g)", eq, inv, worst))
  list(ts = ts, mult = m, ncl = ncl, max_mult = max(m), partial = partial)
}

data(east10, package = "bGMYC4")
canon(east10[[1]], "east10_1")
for (nm in c("mcc_full", "mcc_collapsed")) {
  f <- file.path(BOS, paste0(nm, ".rds"))
  if (file.exists(f)) canon(readRDS(f), nm) else say(nm, ": нет файла")
}
f <- file.path(BOS, "trees_collapsed_800.rds")
if (file.exists(f)) { trs <- readRDS(f)
idx <- unique(round(seq(1, length(trs), length.out = 20)))
mm <- vapply(idx, function(i) canon(trs[[i]], paste0("pool_", i))$max_mult, integer(1))
say("пул: max_mult диапазон ", paste(range(mm), collapse = "..")) }
say("ГОТОВО: ", format(Sys.time()))