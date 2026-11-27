library(bGMYC4)

pm <- readRDS("benchmarks/bosmina/probmats_by_ntrees.rds")[["800"]]
off <- pm[upper.tri(pm)]
cat("=== Попарные вероятности (", length(off), "пар) ===\n")
print(table(cut(off, breaks = c(0,1e-6,1e-4,1e-3,1e-2,0.05,0.5,0.9,1), include.lowest = TRUE)))
cat("Доля пар с 0 < P <= 0.001:", mean(off > 0 & off <= 0.001), "\n")

b8 <- lapply(sprintf("benchmarks/bosmina/runs/batch%02d.rds", 1:8), readRDS)
obj8 <- do.call(c, lapply(b8, function(b) { class(b) <- NULL; b })); class(obj8) <- "multibgmyc"
tm <- vapply(obj8, function(r) mean(r$par[, 3]), numeric(1))
cat("\n=== Средний порог по каждому дереву ===\n"); print(summary(tm))

if (requireNamespace("mcmcse", quietly = TRUE)) {
  e <- vapply(obj8, function(r) mcmcse::ess(r$par[, 3]), numeric(1))
  bad <- which(e < 200)
  cat("Деревьев с ESS(t) < 200:", length(bad), "\n")
  saveRDS(bad, "benchmarks/bosmina/low_ess_trees.rds")
}

obj1 <- b8[[1]]
sp <- bgmyc.spec(obj1)
cat("\n=== Кластеры с апостериорной поддержкой (100 деревьев) ===\n")
cat("Всего уникальных кластеров:", nrow(sp$specprobs), "\n")
cat("С P > 0.5:", sum(sp$specprobs$probability > 0.5),
    "| с P > 0.9:", sum(sp$specprobs$probability > 0.9), "\n")
top <- head(sp$specprobs, 20)
print(data.frame(size = vapply(strsplit(top$cluster, "\t"), length, integer(1)),
                 prob = round(top$probability, 3)))