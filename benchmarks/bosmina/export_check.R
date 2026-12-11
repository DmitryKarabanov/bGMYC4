## 1.3 — проверка CSV-экспорта на природном наборе Bosmina (без MCMC).
## Выходы с метками — строго local_*; в репозиторий только export_check.txt (числа).
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "bosmina")
suppressPackageStartupMessages(library(bGMYC4))
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }

m <- readRDS(file.path(BD, "local_median_800hap.rds"))
if (!inherits(m, "bgmycmedian")) { str(m); stop("В local_median_800hap.rds ожидался объект bgmycmedian.") }
map <- utils::read.csv(file.path(BD, "haplotypes.csv"), stringsAsFactors = FALSE)
say("вход: медиана ", m$n_clusters, " линий, ", length(m$partition),
    " гаплотипов; карта ", nrow(map), " особей")

## 1) гаплотипы: экспорт медианы и чтение обратно
f220 <- file.path(BD, "local_export_220.csv")
d220 <- bgmyc.export(m$partition, f220)
b220 <- utils::read.csv(f220, stringsAsFactors = FALSE)
stopifnot(identical(b220, d220),
          identical(d220$cluster, unname(m$partition)),
          nrow(b220) == length(m$partition))
say("220: туда-обратно identical TRUE; id медианы сохранены; кластеров ",
    length(unique(b220$cluster)))

## 2) особи: разворачивание и экспорт
ind <- bgmyc.expand(m$partition, map)
f601 <- file.path(BD, "local_export_601.csv")
d601 <- bgmyc.export(ind, f601)
b601 <- utils::read.csv(f601, stringsAsFactors = FALSE)
stopifnot(identical(b601, d601), nrow(b601) == nrow(map))
tb <- table(unname(ind), d601$cluster)
stopifnot(all(rowSums(tb > 0) == 1L), all(colSums(tb > 0) == 1L))
say("601: туда-обратно identical TRUE; разбиение то же с точностью до переименования; кластеров ",
    length(unique(b601$cluster)))

## 3) целостность гаплотипов после экспорта
rr <- map[map$is_representative, , drop = FALSE]
rep_of <- stats::setNames(as.character(rr$tree_label), as.character(rr$haplotype_id))
i2r <- stats::setNames(unname(rep_of[as.character(map$haplotype_id)]), as.character(map$tree_label))
reps <- unname(i2r[b601$tip])
hap_ok <- all(tapply(b601$cluster, reps, function(z) length(unique(z))) == 1L)
stopifnot(hap_ok, length(unique(reps)) == length(m$partition))
say("целостность гаплотипов: TRUE (", length(unique(reps)), " гаплотипов, ни один не разорван)")

## 4) сверка с замороженным результатом
stopifnot(m$n_clusters == 36L,
          length(unique(b220$cluster)) == 36L,
          length(unique(b601$cluster)) == 36L)
say("сверка с findings: 36 линий на обоих уровнях — совпало")
say("файлы с метками: local_export_220.csv, local_export_601.csv — НЕ коммитить")
writeLines(out, file.path(BD, "export_check.txt"))