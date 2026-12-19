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
A10 <- clone_A(10L); A20 <- clone_A(20L)
arms <- list(A10 = A10$lik_fast, A20 = A20$lik_fast, B = bGMYC4::bgmyc.lik_fast)
say("плечи: A10 (старый, кап10) | A20 (старый, кап20) | B (новый: кап20+H4+бухгалтерия)")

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
  w <- lapply(arms, run)                       # прогрев — в отброс
  ok <- identical(w$A10$par[,1:3], w$A20$par[,1:3]) && identical(w$A10$par[,1:3], w$B$par[,1:3])
  say(label, ": par identical во всех плечах —", ok,
      "| кэш МБ:", paste(sprintf("%s %.2f", names(w), sapply(w, function(z) z$mb)), collapse = " / "))
  tt <- matrix(NA_real_, cycles, 3, dimnames = list(NULL, names(arms)))
  for (k in seq_len(cycles)) {
    nms <- names(arms)[((seq_along(arms) - 1L + (k - 1L)) %% 3L) + 1L]   # ротация порядка
    for (nm in nms) { invisible(gc()); tt[k, nm] <- run(arms[[nm]])$el }
    say("  цикл", k, ":", paste(sprintf("%s %.2f", colnames(tt), tt[k, ]), collapse = " / "))
  }
  med <- apply(tt, 2, median)
  rB <- tt[, "B"] / tt[, "A10"]; rC <- tt[, "A20"] / tt[, "A10"]
  say(label, "медианы:", paste(sprintf("%s %.2f", names(med), med), collapse = " / "),
      "| B/A10", round(median(rB), 2), "| A20/A10", round(median(rC), 2),
      "| доля циклов B>A10:", sum(rB > 1), "/", cycles)
  list(label = label, med = med, tt = tt, rB = rB, rC = rC, ok = ok,
       mb = sapply(w, function(z) z$mb))
}

data(east10, package = "bGMYC4")
res <- list(bench(east10[[1]], c(3.410213417155656, 4.273916906120883, 10.818436474120736), "east10-215", 5L))
f601 <- file.path(BM, "mcc_full.rds")
if (file.exists(f601)) {
  res[[2]] <- bench(readRDS(f601), c(1.0007751753, 62.1280378156, 10.8184364741), "MCC-601", 4L)
} else say("MCC-601 не найден:", f601, "— второй размер пропущен")

lines <- c("# К1b-3 декомпозиция: кап vs H4 (18.12.2026)",
           "Плечи: A10 старый кап10 | A20 старый кап20 | B новый кап20+H4+бухгалтерия. Прогрев в отброс, ротация, gc.",
           sprintf("Прогон: gibbs m=50000, burnin=5000, thinning=50, seed 42."))
for (r in res) {
  lines <- c(lines, "", sprintf("## %s (par identical: %s)", r$label, r$ok),
             sprintf("Кэш МБ: %s", paste(sprintf("%s %.2f", names(r$mb), r$mb), collapse = " / ")),
             sprintf("Медианы с: %s", paste(sprintf("%s %.2f", names(r$med), r$med), collapse = " / ")),
             sprintf("B/A10 медиана %.2f (медленнее в %d/%d циклов) | A20/A10 медиана %.2f",
                     median(r$rB), sum(r$rB > 1), length(r$rB), median(r$rC)))
}
writeLines(lines, file.path(BN, "perf_k1b3_decomp.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_decomp.md")