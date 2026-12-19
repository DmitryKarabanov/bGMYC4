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
arms <- list(cap10 = clone_A(10L)$lik_fast, cap15 = clone_A(15L)$lik_fast, cap20 = clone_A(20L)$lik_fast)

bench <- function(tr, sc, label, cycles) {
  d0 <- bgmyc.dataprep(tr)
  run <- function(lik) {
    d <- d0; d$.fastcache <- new.env(parent = emptyenv())
    set.seed(42)
    el <- system.time(r <- suppressMessages(bgmyc.gibbs(d, m = 50000, burnin = 5000, thinning = 50,
                                                        py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr$Nnode,
                                                        scale = sc, start = c(0.3, 1, 20), likelihood = lik, prior = bgmyc.prior)))[["elapsed"]]
    mb <- sum(vapply(ls(d$.fastcache), function(k)
      as.numeric(object.size(get0(k, envir = d$.fastcache, inherits = FALSE))), numeric(1))) / 1048576
    list(el = el, par = r[["par"]], mb = mb)
  }
  w <- lapply(arms, run)                                    # прогрев — в отброс
  ok <- all(vapply(w[-1], function(z) identical(w[[1]]$par[,1:3], z$par[,1:3]), logical(1)))
  say(label, "| типсов", length(tr$tip.label), "| par identical:", ok,
      "| кэш МБ:", paste(sprintf("%s %.2f", names(w), sapply(w, function(z) z$mb)), collapse = " / "))
  tt <- matrix(NA_real_, cycles, length(arms), dimnames = list(NULL, names(arms)))
  for (k in seq_len(cycles)) {
    nms <- names(arms)[((seq_along(arms) - 1L + (k - 1L)) %% length(arms)) + 1L]
    for (nm in nms) { invisible(gc()); tt[k, nm] <- run(arms[[nm]])$el }
    say("  цикл", k, ":", paste(sprintf("%s %.2f", colnames(tt), tt[k, ]), collapse = " / "))
  }
  med <- apply(tt, 2, median)
  r15 <- tt[, "cap15"] / tt[, "cap10"]; r20 <- tt[, "cap20"] / tt[, "cap10"]
  say(label, "медианы:", paste(sprintf("%s %.2f", names(med), med), collapse = " / "),
      "| cap15/cap10", round(median(r15), 3), "| cap20/cap10", round(median(r20), 3),
      "| хуже cap10 в", sum(r15 > 1), "/", sum(r20 > 1), "из", cycles)
  list(label = label, n = length(tr$tip.label), med = med, r15 = r15, r20 = r20, ok = ok,
       mb = sapply(w, function(z) z$mb))
}

data(east10, package = "bGMYC4")
res <- list(bench(east10[[1]], c(3.410213417155656, 4.273916906120883, 10.818436474120736), "east10-215", 4L))
f220 <- file.path(BM, "mcc_collapsed.rds"); f601 <- file.path(BM, "mcc_full.rds")
if (file.exists(f220)) res[[length(res)+1L]] <- bench(readRDS(f220),
                                                      c(3.1250226829, 6.5613566086, 13.7804615561), "MCC-220", 4L) else say("нет", f220)
if (file.exists(f601)) res[[length(res)+1L]] <- bench(readRDS(f601),
                                                      c(1.0007751753, 62.1280378156, 10.8184364741), "MCC-601", 3L) else say("нет", f601)

lines <- c("# К1b-3 sweep капа по времени (18.12.2026)",
           "Старый код (без H4/бухгалтерии), клон замороженного env с cap 10/15/20. Прогрев в отброс, ротация, gc.",
           "Прогон: gibbs m=50000, burnin=5000, thinning=50, seed 42, scale по набору.")
for (r in res) lines <- c(lines, "", sprintf("## %s (типсов %d, par identical %s)", r$label, r$n, r$ok),
                          sprintf("Кэш МБ: %s", paste(sprintf("%s %.2f", names(r$mb), r$mb), collapse = " / ")),
                          sprintf("Медианы с: %s", paste(sprintf("%s %.2f", names(r$med), r$med), collapse = " / ")),
                          sprintf("cap15/cap10 %.3f (хуже в %d/%d) | cap20/cap10 %.3f (хуже в %d/%d)",
                                  median(r$r15), sum(r$r15 > 1), length(r$r15), median(r$r20), sum(r$r20 > 1), length(r$r20)))
writeLines(lines, file.path(BN, "perf_k1b3_capsweep.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_capsweep.md")