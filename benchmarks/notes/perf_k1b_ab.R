## ══ К1b-1 · A/B: A из заморозки (старый код) против установленного патча ══
REPO <- "C:/GEN/bGMYC4"
BM <- file.path(REPO, "benchmarks", "bosmina"); BN <- file.path(REPO, "benchmarks", "notes")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
say <- function(...) { cat(..., "\n"); flush.console() }
A <- readRDS(file.path(BM, "local_k1b_A_funcs.rds"))
p <- readRDS(file.path(BM, "local_k1b_pool_partitions.rds"))
m0 <- readRDS(file.path(BM, "local_k1b_median_before.rds"))
P <- p[["partitions"]]; w <- p[["weights"]]; U <- nrow(P)
stopifnot(U == 18110L, !identical(body(A[[".vi"]]), body(bGMYC4:::.vi)))  # A точно старый

## 0. Проводка A после переустановки (малый вход)
ps <- list(partitions = P[1:50, , drop = FALSE], weights = w[1:50] / sum(w[1:50]), tips = p[["tips"]])
class(ps) <- "bgmycpartitions"
mA <- A[["median"]](ps); mB <- bgmyc.median(ps)
stopifnot(identical(mA[["partition"]], mB[["partition"]]),
          max(abs(mA[["vi"]] - mB[["vi"]])) <= 1e-10)
say("проводка A после переустановки: OK")

## 1. Полный median B: cores=1 и cores=16, гейты против m0, пик памяти на cores16
t1 <- system.time(m1 <- bgmyc.median(p))[["elapsed"]]
invisible(gc(reset = TRUE))
t16 <- system.time(m16 <- bgmyc.median(p, cores = 16))[["elapsed"]]
g <- gc(); peak_mb <- sum(g[, ncol(g)])
d_vi <- max(abs(m1[["vi"]] - m0[["vi"]]))
gates <- c(cores_identical = identical(m1, m16),
           partition = identical(m1[["partition"]], m0[["partition"]]),
           row = identical(m1[["row"]], m0[["row"]]),
           clusters = identical(m1[["n_clusters"]], m0[["n_clusters"]]),
           vi = d_vi <= 1e-10,
           expVI = abs(m1[["expected_vi"]] - m0[["expected_vi"]]) <= 1e-10)
print(gates); stopifnot(all(gates))
say("median B: cores1", round(t1, 1), "с | cores16", round(t16, 1), "с | пик", round(peak_mb), "МБ | max dVI", format(d_vi, digits = 3))

## 2. A/B микробенч .ви: те же пары, попеременно, gc перед каждым
set.seed(42)
i0 <- order(w, decreasing = TRUE)[1L]; pi0 <- P[i0, ]
js <- sample.int(U, 2000L, replace = TRUE)
usA <- numeric(5L); usB <- numeric(5L)
for (b in seq_len(5L)) {
  invisible(gc()); usA[b] <- system.time(for (q in js) A[[".vi"]](pi0, P[q, ]))[["elapsed"]] / length(js) * 1e6
  invisible(gc()); usB[b] <- system.time(for (q in js) bGMYC4:::.vi(pi0, P[q, ]))[["elapsed"]] / length(js) * 1e6
}
say(".vi A:", paste(round(usA, 1), collapse = "/"), "| B:", paste(round(usB, 1), collapse = "/"),
    "| ускорение", round(median(usA) / median(usB), 2))

## 3. A/B цена кандидата (18110 пар), попеременно
objA <- function(i) { pi <- P[i, ]; sum(w * vapply(seq_len(U), function(j) A[[".vi"]](pi, P[j, ]), numeric(1))) }
H <- vapply(seq_len(U), function(u) bGMYC4:::.vi_entropy(P[u, ]), numeric(1))
objB <- function(i) { pi <- P[i, ]; Hi <- H[i]
sum(w * vapply(seq_len(U), function(j) max(0, 2 * bGMYC4:::.vi_joint(pi, P[j, ]) - Hi - H[j]), numeric(1))) }
cA <- numeric(5L); cB <- numeric(5L)
for (b in seq_len(5L)) {
  invisible(gc()); cA[b] <- system.time(objA(i0))[["elapsed"]]
  invisible(gc()); cB[b] <- system.time(objB(i0))[["elapsed"]]
}
say("кандидат A:", paste(round(cA, 2), collapse = "/"), "| B:", paste(round(cB, 2), collapse = "/"),
    "| ускорение", round(median(cA) / median(cB), 2))

## 4. Заметка «после»
note <- c(
  "# К1b-1 «после»: .vi tabulate + энтропии + cores (18.12.2026)",
  sprintf("Среда: bGMYC4 %s | %s | BLAS: %s", as.character(packageVersion("bGMYC4")), R.version.string, extSoftVersion()[["BLAS"]]),
  "A/B в одной сессии: A = local_k1b_A_funcs.rds (старый код), B = установленный патч; gc перед каждым, медиана 5 батчей.",
  "",
  "## Гейты (предрегистрация из perf_k1b_before.md)",
  sprintf("cores1==cores16: %s | partition/row/clusters identical: %s | max|dVI|=%.3e (<=1e-10) | dExpVI=%.3e",
          gates[["cores_identical"]], gates[["partition"]] && gates[["row"]] && gates[["clusters"]],
          d_vi, abs(m1[["expected_vi"]] - m0[["expected_vi"]])),
  "",
  "## Тайминги",
  sprintf(".vi мкс: A %s (медиана %.1f) | B %s (медиана %.1f) | ускорение %.2fx",
          paste(round(usA, 1), collapse = "/"), median(usA), paste(round(usB, 1), collapse = "/"), median(usB), median(usA) / median(usB)),
  sprintf("Кандидат с: A %s (медиана %.2f) | B %s (медиана %.2f) | ускорение %.2fx",
          paste(round(cA, 2), collapse = "/"), median(cA), paste(round(cB, 2), collapse = "/"), median(cB), median(cA) / median(cB)),
  sprintf("Полный median B: cores1 %.1f с | cores16 %.1f с (до: 2021.2 с однопоточно, иная сессия).", t1, t16),
  sprintf("Память: пик heap cores16 = %.0f МБ (до: 817 МБ).", peak_mb),
  "",
  "## Ответ",
  sprintf("линий %d | вес %.6f | expected VI %.6f нат | row=%d — как в m0.", m1[["n_clusters"]], m1[["probability"]], m1[["expected_vi"]], m1[["row"]])
)
writeLines(note, file.path(BN, "perf_k1b_after.md"), useBytes = TRUE)
say("Готово. Заметка: benchmarks/notes/perf_k1b_after.md")