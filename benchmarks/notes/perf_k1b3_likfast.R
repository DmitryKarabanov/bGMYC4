REPO <- "C:/GEN/bGMYC4"; BM <- file.path(REPO,"benchmarks","bosmina"); BN <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
say <- function(...) { cat(...,"\n"); flush.console() }
ns <- asNamespace("bGMYC4")
A <- readRDS(file.path(BM, "local_k1b3_A_likfast.rds"))
stopifnot(A$.FAST_CAP == 10L,
          get(".FAST_CAP", envir = ns) == 20L,
          exists(".fast_meta", envir = ns, inherits = FALSE),   # установлена исправленная версия
          !identical(body(A$lik_fast), body(bGMYC4::bgmyc.lik_fast)))
data(east10, package = "bGMYC4"); tr <- east10[[1]]
sc <- c(3.410213417155656, 4.273916906120883, 10.818436474120736)
d0 <- bgmyc.dataprep(tr)
cache_mb <- function(cache) sum(vapply(ls(cache), function(k)
  as.numeric(object.size(get0(k, envir = cache, inherits = FALSE))), numeric(1))) / 1048576
run1 <- function(lik) {
  d <- d0; d$.fastcache <- new.env(parent = emptyenv())
  set.seed(42)
  r <- suppressMessages(bgmyc.gibbs(d, m = 50000, burnin = 5000, thinning = 50,
                                    py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = tr$Nnode,
                                    scale = sc, start = c(0.3, 1, 20), likelihood = lik, prior = bgmyc.prior))
  list(par = r[["par"]], accept = r[["accept"]], mb = cache_mb(d$.fastcache),
       bytes = if (!is.null(get0(".meta", d$.fastcache, inherits = FALSE)))
         bGMYC4:::.cache_bytes(d$.fastcache) else NA_real_)
}

## 1. Гейты (протокол К2)
rA <- run1(A$lik_fast); rB <- run1(bGMYC4::bgmyc.lik_fast)
dlp <- max(abs(rA$par[, 4] - rB$par[, 4]))
g <- c(par = identical(rA$par[, 1:3], rB$par[, 1:3]),
       accept = identical(rA$accept, rB$accept),
       logpost = dlp <= 1e-12)
print(g); stopifnot(all(g))
say("max|dlogpost| =", format(dlp, digits = 3),
    "| кэш A", round(rA$mb, 2), "МБ | кэш B", round(rB$mb, 2), "МБ",
    "| .bytes B", if (is.na(rB$bytes)) "NA" else paste(round(rB$bytes/1048576, 2), "МБ"))

## 2. Тайминги: 3 попеременно, gc перед каждым
tA <- numeric(3); tB <- numeric(3)
for (b in 1:3) {
  invisible(gc()); tA[b] <- system.time(run1(A$lik_fast))[["elapsed"]]
  invisible(gc()); tB[b] <- system.time(run1(bGMYC4::bgmyc.lik_fast))[["elapsed"]]
}
say("gibbs A(кап10,без H4):", paste(round(tA,2),collapse="/"),
    "| B(кап20+H4):", paste(round(tB,2),collapse="/"),
    "| ускорение", round(median(tA)/median(tB), 2))

## 3. Заметка
writeLines(c("# К1b-3 lik_fast: H4 + кап20 + потолок (18.12.2026)",
             sprintf("Прогон: east10[[1]] (215 типсов), gibbs m=50000, burnin=5000, thinning=50, seed 42, scale B1."),
             sprintf("Гейты: par %s | accept %s | max|dlogpost|=%.3e (<=1e-12)", g[["par"]], g[["accept"]], dlp),
             sprintf("gibbs A: %s (медиана %.2f с) | B: %s (медиана %.2f с) | ускорение %.2fx",
                     paste(round(tA,2),collapse="/"), median(tA), paste(round(tB,2),collapse="/"), median(tB), median(tA)/median(tB)),
             sprintf("Кэш (object.size записей): A %.2f МБ (кап10) | B %.2f МБ (кап20); учёт .bytes B = %s МБ. Потолок 1024 МБ — инертен.",
                     rA$mb, rB$mb, if (is.na(rB$bytes)) "NA" else format(round(rB$bytes/1048576, 2), nsmall = 2)),
             "A — local_k1b3_A_likfast.rds (старый код, кап10, без H4); B — установленный патч. Одна сессия, gc перед каждым прогоном."),
           file.path(BN, "perf_k1b3_likfast.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b3_likfast.md")