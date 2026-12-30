## ══ К1b · Замеры «до»: .vi и bgmyc.median, пул Bosmina U=18110 + память ══
## Протокол: батчи с gc перед каждым, медиана; полный median с дефолтами (K=1000).
## Заморозка A — частный env (namespace по имени не переживает переустановку).
REPO <- "C:/GEN/bGMYC4"
BM <- file.path(REPO, "benchmarks", "bosmina")
BN <- file.path(REPO, "benchmarks", "notes")
BL <- file.path(REPO, "benchmarks", "baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
say <- function(...) { cat(..., "\n"); flush.console() }
t_start <- Sys.time()

## 0. Провенанс
GIT <- Sys.which("git")
if (!nzchar(GIT) && file.exists("C:/Program Files/Git/bin/git.exe")) GIT <- "C:/Program Files/Git/bin/git.exe"
git <- function(...) trimws(system2(GIT, c("-C", REPO, ...), stdout = TRUE))
head7 <- substr(git("rev-parse", "HEAD"), 1, 7)
say("HEAD", head7, "| bGMYC4", as.character(packageVersion("bGMYC4")), "|", R.version.string)
stopifnot(packageVersion("bGMYC4") == "4.4.0")
f_trees <- file.path(BM, "trees_collapsed_800.rds")
f_snap  <- file.path(BL, "B2_800_hap.rds")
md5in <- tools::md5sum(c(f_trees, f_snap))

## 1. Пул без MCMC (рецепт partitions_check.R)
trees <- readRDS(f_trees); snap <- readRDS(f_snap)
stopifnot(length(trees) == 800L, is.list(snap[["par"]]), length(snap[["par"]]) == 800L)
cl <- parallel::makeCluster(16L)
invisible(parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL }))
parallel::clusterExport(cl, "trees", envir = environment())
mr <- parallel::parLapplyLB(cl, trees, function(tr) bgmyc.dataprep(tr)[["mrca.nodes"]])
parallel::stopCluster(cl); rm(cl)
res <- structure(lapply(seq_along(trees), function(q)
  structure(list(par = snap[["par"]][[q]], tree = trees[[q]], mrca = mr[[q]]),
            class = "singlebgmyc")), class = "multibgmyc")
t_part <- system.time(p <- bgmyc.partitions(res))[["elapsed"]]
P <- p[["partitions"]]; w <- p[["weights"]]; U <- nrow(P)
kw <- apply(P, 1L, max); mcw <- sum(kw * w)
thr_all <- unlist(lapply(snap[["par"]], function(mm) mm[, 3]), use.names = FALSE)
g1 <- c(U = U == 18110L, samples = p[["n_samples"]] == 720000L,
        tips = length(p[["tips"]]) == 220L, weights = abs(sum(w) - 1) < 1e-10,
        mean_k = abs(mcw - mean(thr_all)) < 1e-8, anchor = abs(mcw - 36.9114) < 1e-3)
say("пул: U =", U, "| выборок", p[["n_samples"]], "| partitions", round(t_part, 2), "с | mean k", round(mcw, 4))
print(g1); stopifnot(all(g1))

## 2. Заморозка «A»: частный env, НЕ голые замыкания
A <- new.env(parent = baseenv())
A[[".vi"]] <- bGMYC4:::.vi;    environment(A[[".vi"]]) <- A
A[["median"]] <- bgmyc.median; environment(A[["median"]]) <- A
ps <- list(partitions = P[1:50, , drop = FALSE], weights = w[1:50] / sum(w[1:50]), tips = p[["tips"]])
class(ps) <- "bgmycpartitions"
stopifnot(identical(A[["median"]](ps), bgmyc.median(ps)))   # сверка проводки ДО длинного прогона
say("заморозка A: identical на 50 разбиениях TRUE")
saveRDS(A, file.path(BM, "local_k1b_A_funcs.rds"))
saveRDS(p, file.path(BM, "local_k1b_pool_partitions.rds"))

## 3. Микробенч .vi: форма как в obj() — фиксированный кандидат, случайные j
set.seed(42)
vi <- bGMYC4:::.vi
i0 <- order(w, decreasing = TRUE)[1L]; pi0 <- P[i0, ]
js <- sample.int(U, 2000L, replace = TRUE)
vi_us <- numeric(5L)
for (b in seq_len(5L)) {
  invisible(gc())
  vi_us[b] <- system.time(for (q in js) vi(pi0, P[q, ]))[["elapsed"]] / length(js) * 1e6
}
say(".vi, мкс/вызов:", paste(round(vi_us, 1), collapse = " / "), "| медиана", round(median(vi_us), 1))

## 4. Цена одного кандидата (obj дословно как в median)
obj <- function(i) { pi <- P[i, ]; sum(w * vapply(seq_len(U), function(j) vi(pi, P[j, ]), numeric(1))) }
cand_s <- numeric(2L)
for (b in seq_len(2L)) { invisible(gc()); cand_s[b] <- system.time(obj(i0))[["elapsed"]] }
say("цена кандидата, с:", paste(round(cand_s, 2), collapse = " / "))

## 5. Полный median с дефолтами + пик памяти
say("старт полного median: проекция ~", round(median(cand_s) * 1000 / 60), "мин; машину не нагружать ...")
invisible(gc(reset = TRUE))
med_s <- system.time(m <- bgmyc.median(p))[["elapsed"]]
g <- gc(); peak_mb <- sum(g[, ncol(g)])          # «max used (Mb)», Ncells + Vcells
say("median:", round(med_s / 60, 1), "мин | пик heap", round(peak_mb), "МБ")
g2 <- c(clusters = m[["n_clusters"]] == 36L,
        prob = abs(m[["probability"]] - 0.0041) < 5e-4,
        expVI = abs(m[["expected_vi"]] - 0.2985) < 1e-3,
        K = m[["candidates"]] == 1000L, approx = isFALSE(m[["exact"]]),
        vi_len = length(m[["vi"]]) == U,
        expVI_sum = identical(m[["expected_vi"]], sum(w * m[["vi"]])))
print(g2); stopifnot(all(g2))
saveRDS(m, file.path(BM, "local_k1b_median_before.rds"))

## 6. Публичная заметка
p_mb <- as.numeric(object.size(p)) / 1048576
note <- c(
  "# К1b «до»: .vi / bgmyc.median, пул Bosmina U=18110 (18.12.2026)",
  "",
  sprintf("Среда: HEAD %s | bGMYC4 %s | %s | BLAS: %s | RNG: %s",
          head7, as.character(packageVersion("bGMYC4")), R.version.string,
          extSoftVersion()[["BLAS"]], paste(RNGkind(), collapse = "/")),
  sprintf("md5 входов: trees_collapsed_800.rds %s | B2_800_hap.rds %s", md5in[[1]], md5in[[2]]),
  "Протокол: батчи с gc перед каждым, медиана; полный median с дефолтами (cover=0.99, K=1000).",
  "",
  "## Гейты пула",
  sprintf("U=%d, выборок=%d, типсов=%d, сумма весов=%.12f, mean k=%.4f (якорь 36.9114), partitions=%.2f с",
          U, p[["n_samples"]], length(p[["tips"]]), sum(w), mcw, t_part),
  "",
  "## Тайминги «до»",
  sprintf(".vi: %s мкс/вызов (5×2000, seed 42); медиана %.1f мкс. Якорь 1.1: 166.7 мкс (иная сессия, ориентир).",
          paste(round(vi_us, 1), collapse = " / "), median(vi_us)),
  sprintf("Кандидат (18110 VI): %s с. Полный median: %.1f с (%.1f мин), K=%d, exact=FALSE.",
          paste(round(cand_s, 2), collapse = " / "), med_s, med_s / 60, m[["candidates"]]),
  sprintf("Память: object.size(p)=%.1f МБ; пик heap за median=%.0f МБ (gc reset→max used).", p_mb, peak_mb),
  "",
  "## Ответ (якоря findings 1.1/1.2)",
  sprintf("линий %d (якорь 36) | вес %.6f (якорь 0.0041) | expected VI %.6f нат (якорь 0.2985) | row=%d",
          m[["n_clusters"]], m[["probability"]], m[["expected_vi"]], m[["row"]]),
  "",
  "## Заморозка для A/B после патча (benchmarks/bosmina/, под .gitignore)",
  "local_k1b_A_funcs.rds — env A: .vi + median со СТАРЫМ кодом (частный env, переживает переустановку);",
  "local_k1b_pool_partitions.rds — p; local_k1b_median_before.rds — m (эталон сверки).",
  "",
  "## Предрегистрация гейтов К1b (объявлено ДО патча)",
  "- partition / row / n_clusters: identical; vi / expected_vi: <=1e-10 (tabulate меняет порядок суммирования H_joint);",
  "- порог ties 1e-12 в median не меняется; .vi-guard: is.integer && min>0 && max<=length, иначе fallback table;",
  "- после патча: A/B попеременно в одной сессии с gc (A из local_k1b_A_funcs.rds), медиана из 5 батчей.",
  sprintf("Полное время скрипта: %.1f мин.", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
)
writeLines(note, file.path(BN, "perf_k1b_before.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b_before.md; заморозка: benchmarks/bosmina/local_k1b_*.rds")