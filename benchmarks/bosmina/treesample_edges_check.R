# 1.6: валидация диагностики отрицательных ветвей (протокол B, B1-B2)
# + внешние якоря 2.2c + проверка сжатого multiPhylo. Пакет не меняется.
# Лог публичный, без меток типсов.
REPO <- "C:/GEN/bGMYC4"; BOS <- file.path(REPO, "benchmarks", "bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
LOG <- file.path(BOS, "step16.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("1.6 старт: ", format(Sys.time()), " | пакет ",
    as.character(packageVersion("bGMYC4")))

F0 <- file.path(BOS, "local_treesample_pre16.rds")
if (!file.exists(F0)) stop("Нет слепка 'до': ", F0)
old <- readRDS(F0)
if (!is.null(old$edges)) stop("Слепок 'до' уже содержит edges — это не старая версия")

## B1: прежние поля обязаны совпасть побитово
trs <- readRDS(file.path(BOS, "trees_collapsed_800.rds"))
idx <- unique(round(seq(1, length(trs), length.out = 20)))
sub <- lapply(idx, function(i) trs[[i]])   # ручной список — как при снятии 'до'
new <- suppressWarnings(bgmyc.treesample(sub))
if (is.null(new$edges))
  stop("В УСТАНОВЛЕННОМ пакете нет поля edges. Выполни ",
       "devtools::install('C:/GEN/bGMYC4'), перезапусти сессию и повтори.")

nm <- setdiff(names(old), "edges")
ok <- vapply(nm, function(f) identical(old[[f]], new[[f]]), logical(1))
say("── B1: прежние поля identical ──")
for (f in nm) say(sprintf("  %-12s %s", f, ok[[f]]))
if (!all(ok)) {
  for (f in nm[!ok])
    say(paste(capture.output(all.equal(old[[f]], new[[f]])), collapse = "\n"))
  stop("СТОП: прежние поля изменились")
}
say("  edges добавлено; negatives = ", sum(new$edges$summary$n_negative),
    ", inversions = ", sum(new$edges$summary$n_inversions), " (ожидаю 0 / 0)")
stopifnot(sum(new$edges$summary$n_negative) == 0L,
          sum(new$edges$summary$n_inversions) == 0L,
          new$edges$nested$n_thresholds == 0L)

## Причина падения: сжатый multiPhylo (метки в attr TipLabel)
say("\n── сжатый multiPhylo ──")
data(east10, package = "bGMYC4")
zc <- suppressWarnings(bgmyc.treesample(east10[1:3]))
say("  east10[1:3]: n_tips = ", zc$n_tips, " (ожидаю 215); negatives = ",
    sum(zc$edges$summary$n_negative), "; inversions = ",
    sum(zc$edges$summary$n_inversions))
stopifnot(zc$n_tips == 215L,
          sum(zc$edges$summary$n_negative) == 0L,
          sum(zc$edges$summary$n_inversions) == 0L)

## Внешние якоря 2.2c на MCC-601
say("\n── MCC-601: якоря 2.2c ──")
mf <- readRDS(file.path(BOS, "mcc_full.rds"))
z <- suppressWarnings(bgmyc.treesample(list(mf, mf)))
say(paste(capture.output(print(z$edges$summary, row.names = FALSE)), collapse = "\n"))
say(sprintf("  nested: tree %s | n_thresholds %d | t %s..%s",
            z$edges$nested$tree, z$edges$nested$n_thresholds,
            z$edges$nested$t_min, z$edges$nested$t_max))
stopifnot(all(z$edges$summary$n_negative == 16L),
          all(z$edges$summary$n_inversions == 16L),
          abs(min(z$edges$summary$min_negative) + 0.2948) < 1e-3,
          z$edges$nested$n_thresholds == 268L,
          z$edges$nested$t_min == 126L, z$edges$nested$t_max == 443L)
say("Якоря 2.2c сошлись (16 / -0.2948 / 16 инверсий / 268 / t 126..443)")
say("ГОТОВО: ", format(Sys.time()))