## 1.3 — проверка CSV-экспорта на симуляции S1a с известной истиной.
## Демо-прогон simulate.R НЕ исполняется: загружаются только определения функций.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
suppressPackageStartupMessages(library(bGMYC4))
suppressPackageStartupMessages(library(ape))
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }

ex <- parse(file.path(SD, "simulate.R"))
nf <- 0L
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
    eval(e, envir = globalenv()); nf <- nf + 1L
  }
}
stopifnot(is.function(sim_s1a), is.function(pair_f1), nf >= 3L)
say("загружено определений функций из simulate.R: ", nf, " (демо-прогон не исполнялся)")

S <- 20L; sim_seed <- 1000L * S + 1L
fx <- sim_s1a(S, seed = sim_seed)
tr <- fx$tree; tv <- fx$truth[tr$tip.label]
stopifnot(ape::Ntip(tr) == 601L, ape::is.ultrametric(tr), ape::is.binary(tr),
          !any(tr$edge.length[tr$edge[, 2] <= ape::Ntip(tr)] == 0),
          setequal(names(fx$truth), tr$tip.label))
say("фикстура S1a: S=", S, ", seed=", sim_seed, ", типсов ", ape::Ntip(tr),
    ", истинных видов ", length(unique(tv)), ", структурные проверки TRUE")

set.seed(4242L)
res <- bgmyc.singlephy(tr, mcmc = 5000, burnin = 500, thinning = 25,
                       py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL)
p <- bgmyc.partitions(res); m <- bgmyc.median(p)
f1_before <- pair_f1(tv, m$partition[tr$tip.label])
say("медиана: ", m$n_clusters, " линий; F1 против истины = ", round(f1_before, 4))

f <- file.path(SD, "local_s1_export.csv")
d <- bgmyc.export(m$partition, f)
b <- utils::read.csv(f, stringsAsFactors = FALSE)
stopifnot(identical(b, d), identical(d$cluster, unname(m$partition)))
vb <- stats::setNames(b$cluster, b$tip)[tr$tip.label]
f1_after <- pair_f1(tv, vb)
stopifnot(identical(f1_before, f1_after))
say("экспорт медианы: туда-обратно identical TRUE; F1 после = ", round(f1_after, 4),
    " — идентичен F1 до экспорта")

pm <- spec.probmat(res)
cl <- bgmyc.point(pm, 0.05)
f2 <- file.path(SD, "local_s1_export_point.csv")
d2 <- bgmyc.export(cl, f2)
b2 <- utils::read.csv(f2, stringsAsFactors = FALSE)
stopifnot(identical(b2, d2))
v2 <- stats::setNames(b2$cluster, b2$tip)[tr$tip.label]
labs <- unlist(cl, use.names = FALSE)
stopifnot(!anyNA(match(tr$tip.label, labs)))
k2 <- rep(seq_along(cl), lengths(cl))[match(tr$tip.label, labs)]
tb <- table(k2, v2)
stopifnot(all(rowSums(tb > 0) == 1L), all(colSums(tb > 0) == 1L))
say("экспорт point@0.05 (список): туда-обратно identical TRUE; разбиение то же; кластеров ",
    length(unique(v2)))
say("файлы с метками: local_s1_export.csv, local_s1_export_point.csv — не коммитить")
say("примечание: цепь намеренно короткая (5000 итераций, scale по умолчанию) — проверяется инвариантность экспорта, не точность метода; F1 не является оценкой качества делимитации")
writeLines(out, file.path(SD, "s1_export_check.txt"))