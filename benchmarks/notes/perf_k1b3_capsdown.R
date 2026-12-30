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
caps <- c(2L, 4L, 6L, 8L, 10L, 20L)
arms <- setNames(lapply(caps, function(cc) clone_A(cc)$lik_fast), paste0("cap", caps))
M <- 30000L; BU <- 3000L; TH <- 30L      #.absolute времена несравнимы с прошлыми sweep (иной m), только отношения внутри дерева
brk <- c(0, 2, 4, 6, 8, 10, 15, 20, 40, Inf)

bench_tree <- function(tr, label, sc, cycles = 3L) {
  d0 <- bgmyc.dataprep(tr); NNt <- tr$Nnode
  Ln <- rep(NA_real_, NNt)
  for (ti in 2:NNt) {
    n <- d0$n[[ti]]; if (is.null(n) || n < 1L) next
    mat <- d0$list.i.mat[[ti]]
    Ln[ti] <- length(unique(as.vector(mat[seq_len(n), , drop = FALSE]))) / n
  }
  V <- new.env(parent = emptyenv()); V$v <- integer(NNt)
  cnt_lik <- function(params, data) {
    ti <- as.integer(params[3])
    if (!is.na(ti) && ti >= 2L && ti <= NNt) V$v[ti] <- V$v[ti] + 1L
    arms[["cap10"]](params, data)
  }
  dc <- d0; dc$.fastcache <- new.env(parent = emptyenv()); set.seed(42)
  invisible(suppressMessages(bgmyc.gibbs(dc, m = M, burnin = BU, thinning = TH,
                                         py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NNt, scale = sc,
                                         start = c(0.3, 1, 20), likelihood = cnt_lik, prior = bgmyc.prior)))
  z <- cut(Ln, brk); tot <- sum(V$v)
  traf <- sapply(levels(z), function(lv) sum(V$v[which(z == lv)]))
  say(label, " типсов ", length(tr$tip.label), " | вызовов ", tot, " | трафик по L/n, %:", sep = "")
  say("   ", paste(sprintf("%s %.1f", names(traf), 100 * traf / tot), collapse = "  "))
  
  run <- function(lik) {
    d <- d0; d$.fastcache <- new.env(parent = emptyenv()); set.seed(42)
    system.time(suppressMessages(bgmyc.gibbs(d, m = M, burnin = BU, thinning = TH,
                                             py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NNt, scale = sc,
                                             start = c(0.3, 1, 20), likelihood = lik, prior = bgmyc.prior)))[["elapsed"]]
  }
  invisible(lapply(arms, run))                       # прогрев — в отброс
  tt <- matrix(NA_real_, cycles, length(arms), dimnames = list(NULL, names(arms)))
  for (k in seq_len(cycles)) {
    ord <- names(arms)[((seq_along(arms) - 1L + (k - 1L)) %% length(arms)) + 1L]
    for (nm in ord) { invisible(gc()); tt[k, nm] <- run(arms[[nm]]) }
  }
  med <- apply(tt, 2, median); rel <- med / med[["cap10"]]
  say("   медианы с: ", paste(sprintf("%s %.2f", names(med), med), collapse = "  "))
  say("   к cap10:   ", paste(sprintf("%s %.3f", names(rel), rel), collapse = "  "))
  list(tab = data.frame(tree = label, tips = length(tr$tip.label), cap = names(med),
                        med_s = as.numeric(med), rel = as.numeric(rel)),
       traffic = data.frame(tree = label, zone = names(traf), pct = 100 * as.numeric(traf) / tot))
}

data(east10, package = "bGMYC4")
jobs <- list(list(east10[[1]], "east10-215", c(3.410213417155656, 4.273916906120883, 10.818436474120736)))
f220 <- file.path(BM,"mcc_collapsed.rds"); f601 <- file.path(BM,"mcc_full.rds")
if (file.exists(f220)) jobs[[length(jobs)+1L]] <- list(readRDS(f220), "MCC-220", c(3.1250226829, 6.5613566086, 13.7804615561))
if (file.exists(f601)) jobs[[length(jobs)+1L]] <- list(readRDS(f601), "MCC-601", c(1.0007751753, 62.1280378156, 10.8184364741))
out <- lapply(jobs, function(j) bench_tree(j[[1]], j[[2]], j[[3]]))
tab <- do.call(rbind, lapply(out, function(o) o$tab)); traf <- do.call(rbind, lapply(out, function(o) o$traffic))
saveRDS(list(tab = tab, traffic = traf), file.path(BM, "local_k1b3_capsdown.rds"))
lines <- c("# К1b-3 sweep капа ВНИЗ + трафик по L/n (18.12.2026)",
           sprintf("Старый код, клоны cap 2/4/6/8/10/20. m=%d, burnin=%d, thinning=%d, seed 42. Прогрев в отброс, ротация, gc, 3 цикла.", M, BU, TH),
           "Отношения — внутри дерева; абсолютные времена несравнимы с прежними sweep (иной m).", "",
           "## Трафик вызовов по зонам L/n, %", paste(sprintf("%s %s %.1f", traf$tree, traf$zone, traf$pct), collapse = "\n"),
           "", "## Медианы и отношение к cap10",
           paste(sprintf("%s cap=%s %.2f с (%.3f)", tab$tree, tab$cap, tab$med_s, tab$rel), collapse = "\n"))
writeLines(lines, file.path(BN, "perf_k1b3_capsdown.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_capsdown.md")