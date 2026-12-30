REPO <- "C:/GEN/bGMYC4"; BM <- file.path(REPO,"benchmarks","bosmina"); BN <- file.path(REPO,"benchmarks","notes")
SIM <- file.path(REPO,"benchmarks","sim")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
say <- function(...) { cat(...,"\n"); flush.console() }

collect_trees <- function(o, depth = 0L, acc = list()) {
  if (inherits(o, "phylo")) { acc[[length(acc)+1L]] <- o; return(acc) }
  if (is.list(o) && depth < 4L) for (x in o) acc <- collect_trees(x, depth+1L, acc)
  acc
}
tkey <- function(tr) paste(length(tr$tip.label), tr$Nnode, round(sum(tr$edge.length), 4))
dedupe <- function(trs) { if (!length(trs)) return(trs); trs[!duplicated(vapply(trs, tkey, character(1)))] }

SOURCES <- list(
  list(label = "east10",       get  = function() { data(east10, package="bGMYC4"); as.list(east10) }, cap = 3L),
  list(label = "Bosmina-220",  path = file.path(BM, "mcc_collapsed.rds"), cap = 1L),
  list(label = "Bosmina-601",  path = file.path(BM, "mcc_full.rds"),      cap = 1L),
  list(label = "Bosmina-pool", path = file.path(BM, "trees_collapsed_800.rds"), cap = 3L, pool = TRUE),
  list(label = "m21e-S20",     path = file.path(SIM, "m21e", "chains_S20_r1.rds"), cap = 1L),
  list(label = "m21e-S40",     path = file.path(SIM, "m21e", "chains_S40_r2.rds"), cap = 1L),
  list(label = "m21e-S60",     path = file.path(SIM, "m21e", "chains_S60_r1.rds"), cap = 1L),
  list(label = "s4",           path = file.path(SIM, "s4",  "fixtures.rds"), cap = 2L),
  list(label = "x24",          path = file.path(SIM, "x24", "fixtures.rds"), cap = 1L),
  list(label = "c2",           path = file.path(SIM, "c2_setup.rds"), cap = 1L)
)
load_src <- function(s) {
  tryCatch({
    trs <- if (!is.null(s$get)) s$get() else if (file.exists(s$path)) collect_trees(readRDS(s$path)) else list()
    trs <- dedupe(trs)
    if (isTRUE(s$pool) && length(trs) >= 800L) trs <- trs[c(1L, 400L, 800L)] else trs <- head(trs, s$cap)
    trs
  }, error = function(e) { say("  ОШИБКА чтения ", s$label, ": ", conditionMessage(e)); list() })
}
panel <- list()
for (s in SOURCES) {
  trs <- load_src(s)
  say(sprintf("%-14s деревьев %d | типсы: %s", s$label, length(trs),
              if (length(trs)) paste(vapply(trs, function(t) length(t$tip.label), integer(1)), collapse=",") else "—"))
  for (i in seq_along(trs)) panel[[length(panel)+1L]] <- list(trs[[i]], sprintf("%s-%d", s$label, i))
}
say("ПАНЕЛЬ:", length(panel), "деревьев")

A <- readRDS(file.path(BM, "local_k1b3_A_likfast.rds"))
E <- new.env(parent = parent.env(A))
for (nm in ls(A, all.names = TRUE)) assign(nm, get(nm, envir = A), envir = E)
E$.FAST_CAP <- 1000000L
for (nm in c(".fast_build", ".fast_tab", "lik_fast")) environment(E[[nm]]) <- E

probe <- function(tr, label, nthr = 20L, reps = 800L, batches = 3L) {
  d0 <- bgmyc.dataprep(tr)
  tis <- unique(as.integer(round(seq(2, tr$Nnode, length.out = nthr))))
  rows <- list()
  for (ti in tis) {
    n <- d0$n[[ti]]; if (is.null(n) || n < 1L) next
    mat <- d0$list.i.mat[[ti]]; NN <- ncol(mat)
    L <- length(unique(as.vector(mat[seq_len(n), , drop = FALSE])))
    p <- c(0.3, 1.2, ti)
    d <- d0; d$.fastcache <- new.env(parent = emptyenv())
    if (isFALSE(E$.fast_tab(d, ti, d$.fastcache))) next
    tb_ms <- system.time(E$.fast_build(d0, ti))[["elapsed"]] * 1000
    uf <- numeric(batches); ul <- numeric(batches)
    for (b in seq_len(batches)) {
      invisible(gc()); uf[b] <- system.time(for (k in seq_len(reps)) E$lik_fast(p, d))[["elapsed"]] / reps * 1e6
      invisible(gc()); ul[b] <- system.time(for (k in seq_len(reps)) bgmyc.lik(p, d))[["elapsed"]] / reps * 1e6
    }
    rows[[length(rows)+1L]] <- data.frame(tree = label, tips = length(tr$tip.label),
                                          ti = ti, n = n, L = L, NN = NN, L_n = L/n, us_fast = median(uf), us_lik = median(ul),
                                          ratio = median(uf)/median(ul), build_ms = tb_ms)
  }
  r <- do.call(rbind, rows)
  win <- r$L_n[r$ratio < 1]; lose <- r$L_n[r$ratio >= 1]
  say(sprintf("%-16s типсов %3d | порогов %2d | fast дешевле в %2d | ratio %.3f | кроссовер L/n %s → %s",
              label, r$tips[1], nrow(r), sum(r$ratio < 1), median(r$ratio),
              if (length(win)) round(max(win),1) else "—", if (length(lose)) round(min(lose),1) else "—"))
  r
}
tab <- do.call(rbind, lapply(panel, function(z) probe(z[[1]], z[[2]])))
saveRDS(tab, file.path(BM, "local_k1b3_probe.rds"))

lines <- c("# К1b-3 зонд: панель деревьев (18.12.2026)",
           "Разрешительный клон; свежий кэш на порог; 3 батча × 800 вызовов, gc, медиана. params=c(0.3,1.2,t).",
           "ratio = us_fast/us_lik (<1 — быстрый путь дешевле). Оси: размер, структура (S20/40/60 при 601), семейство.")
for (lbl in unique(tab$tree)) {
  s <- tab[tab$tree == lbl, ]; win <- s$L_n[s$ratio < 1]; lose <- s$L_n[s$ratio >= 1]
  lines <- c(lines, "", sprintf("## %s (типсов %d, NN %d): порогов %d, fast дешевле в %d, медиана ratio %.3f",
                                lbl, s$tips[1], s$NN[1], nrow(s), sum(s$ratio < 1), median(s$ratio)),
             sprintf("L/n квантили: %s", paste(round(quantile(s$L_n, c(0,.25,.5,.75,1)),1), collapse=" / ")),
             sprintf("кроссовер: выигрышный ≤ %s | проигрышный ≥ %s",
                     if (length(win)) round(max(win),1) else "—", if (length(lose)) round(min(lose),1) else "—"))
}
writeLines(lines, file.path(BN, "perf_k1b3_probe.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_probe.md; данные: local_k1b3_probe.rds")

tab <- readRDS("C:/GEN/bGMYC4/benchmarks/bosmina/local_k1b3_probe.rds")
cols <- c("tree","ti","n","L","L_n","us_fast","us_lik","ratio","build_ms")
cat("== проигрышные пороги (ratio >= 1) ==\n")
los <- tab[tab$ratio >= 1, ]
print(los[order(los$tree, los$ti), cols], row.names = FALSE, digits = 3)
cat("\n== маргинальная зона L/n в (5, 40] ==\n")
mar <- tab[tab$L_n > 5 & tab$L_n <= 40, ]
print(mar[order(mar$tree, mar$L_n), cols], row.names = FALSE, digits = 3)

brk <- c(0, 2, 5, 10, 15, 20, 40, Inf)
z <- cut(tab$L_n, brk)
cat("\nзона L/n     | порогов | проигрышных | медиана ratio | медиана build_ms\n")
for (lv in levels(z)) { s <- tab[z == lv, ]; if (!nrow(s)) next
cat(sprintf("%-12s %5d %8d      %.3f          %.2f\n",
            lv, nrow(s), sum(s$ratio >= 1), median(s$ratio), median(s$build_ms))) }

w <- tab[tab$ratio < 1, ]; zw <- cut(w$L_n, brk)
w$be <- w$build_ms * 1000 / (w$us_lik - w$us_fast)   # визитов до окупаемости построения
cat("\nзона L/n     | визитов до окупаемости построения (медиана)\n")
for (lv in levels(zw)) { s <- w[zw == lv, ]; if (nrow(s)) cat(sprintf("%-12s %.0f\n", lv, median(s$be))) }
