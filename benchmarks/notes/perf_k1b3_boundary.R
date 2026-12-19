REPO <- "C:/GEN/bGMYC4"; BM <- file.path(REPO,"benchmarks","bosmina"); BN <- file.path(REPO,"benchmarks","notes")
SIM <- file.path(REPO,"benchmarks","sim")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({library(bGMYC4); library(ape)})
say <- function(...) { cat(...,"\n"); flush.console() }
A <- readRDS(file.path(BM, "local_k1b3_A_likfast.rds"))
clone_A <- function(cap) {
  E <- new.env(parent = parent.env(A))
  for (nm in ls(A, all.names = TRUE)) assign(nm, get(nm, envir = A), envir = E)
  E$.FAST_CAP <- as.integer(cap)
  for (nm in c(".fast_build", ".fast_tab", "lik_fast")) environment(E[[nm]]) <- E
  E
}
arms <- list(cap10 = clone_A(10L)$lik_fast, cap20 = clone_A(20L)$lik_fast)
sc601 <- c(1.0007751753, 62.1280378156, 10.8184364741)
sc220 <- c(3.1250226829, 6.5613566086, 13.7804615561)
scE   <- c(3.410213417155656, 4.273916906120883, 10.818436474120736)

bench2 <- function(tr, label, sc, cycles = 3L) {
  ok <- tryCatch({ d0 <- bgmyc.dataprep(tr); TRUE }, error = function(e) { say("  пропуск ", label, ": ", conditionMessage(e)); FALSE })
  if (!ok) return(NULL)
  run <- function(lik) {
    d <- d0; d$.fastcache <- new.env(parent = emptyenv()); set.seed(42)
    system.time(suppressMessages(bgmyc.gibbs(d, m = 50000, burnin = 5000, thinning = 50,
                                             py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr$Nnode, scale = sc,
                                             start = c(0.3, 1, 20), likelihood = lik, prior = bgmyc.prior)))[["elapsed"]]
  }
  invisible(lapply(arms, run))                      # прогрев — в отброс
  tt <- matrix(NA_real_, cycles, 2, dimnames = list(NULL, names(arms)))
  for (k in seq_len(cycles)) {
    ord <- if (k %% 2L) names(arms) else rev(names(arms))
    for (nm in ord) { invisible(gc()); tt[k, nm] <- run(arms[[nm]]) }
  }
  r <- tt[, "cap20"] / tt[, "cap10"]
  say(sprintf("%-18s типсов %3d | cap10 %6.2f | cap20 %6.2f | ratio %.3f | хуже в %d/%d",
              label, length(tr$tip.label), median(tt[,"cap10"]), median(tt[,"cap20"]), median(r), sum(r > 1), cycles))
  data.frame(label = label, tips = length(tr$tip.label), cap10 = median(tt[,"cap10"]),
             cap20 = median(tt[,"cap20"]), ratio = median(r), worse = sum(r > 1), cycles = cycles)
}

m601 <- readRDS(file.path(BM,"mcc_full.rds")); m220 <- readRDS(file.path(BM,"mcc_collapsed.rds"))
data(east10, package = "bGMYC4")
set.seed(20261218)
ladder <- list()
for (n in c(500L, 400L, 300L, 250L)) {
  keep <- sort(sample(m601$tip.label, n))
  ladder[[paste0("prune-", n)]] <- list(ape::drop.tip(m601, setdiff(m601$tip.label, keep)), sc601)
}
ladder[["MCC-601"]] <- list(m601, sc601); ladder[["MCC-220"]] <- list(m220, sc220)
ladder[["east10-1"]] <- list(east10[[1]], scE)
say("== ЛЕСТНИЦА ==")
res <- do.call(rbind, lapply(names(ladder), function(nm) bench2(ladder[[nm]][[1]], nm, ladder[[nm]][[2]])))

find_tree <- function(o, d = 0L) { if (inherits(o,"phylo")) return(o)
  if (is.list(o) && d < 4L) for (x in o) { r <- find_tree(x, d+1L); if (!is.null(r)) return(r) }; NULL }
say("== HOLD-OUT ==")
ho <- list()
ho[["east10-5"]] <- list(east10[[5]], scE)
t8 <- readRDS(file.path(BM,"trees_collapsed_800.rds")); ho[["pool-400"]] <- list(t8[[400]], sc220)
tr60 <- find_tree(readRDS(file.path(SIM,"m21e","chains_S60_r1.rds")))
if (!is.null(tr60)) ho[["m21e-S60"]] <- list(tr60, sc601)
res_ho <- do.call(rbind, lapply(names(ho), function(nm) bench2(ho[[nm]][[1]], nm, ho[[nm]][[2]])))

all <- rbind(transform(res, set="ladder"), transform(res_ho, set="holdout"))
saveRDS(all, file.path(BM, "local_k1b3_boundary.rds"))
lines <- c("# К1b-3 граница капа: лестница размеров + hold-out (18.12.2026)",
           "Старый код, клоны cap10/cap20. Прогрев в отброс, ротация, gc, 3 цикла. Отношение внутри дерева.",
           "Пруненные деревья — вложенные поднаборы MCC-601 (seed 20261218), scale 601 в обоих плечах.",
           "", "label / tips / cap10 / cap20 / ratio / хуже циклов / набор:",
           apply(all, 1, function(z) sprintf("%s / %s / %.2f / %.2f / %.3f / %s из %s / %s",
                                             z[["label"]], z[["tips"]], as.numeric(z[["cap10"]]), as.numeric(z[["cap20"]]),
                                             as.numeric(z[["ratio"]]), z[["worse"]], z[["cycles"]], z[["set"]])))
writeLines(lines, file.path(BN,"perf_k1b3_boundary.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_boundary.md")