# benchmarks/04_bosmina_pilot.R — пилот: время и память на 601 кончике
library(bGMYC4); library(ape)

tr <- readRDS("benchmarks/bosmina/consensus_noOG.rds")
cat("Дерево:", length(tr$tip.label), "кончиков\n")

dp <- try(bgmyc.dataprep(tr), silent = TRUE)   # размер предрасчётов на 1 дерево
if (!inherits(dp, "try-error")) {
  cat("Предрасчёты на одно дерево:", format(object.size(dp), units = "Mb"), "\n"); rm(dp)
}
invisible(gc(reset = TRUE))

run <- function(m, burn) {
  set.seed(42)
  unname(system.time(bgmyc.singlephy(tr, mcmc = m, burnin = burn, thinning = 20))["elapsed"])
}
s1 <- run(1000, 200); s3 <- run(3000, 600)
per_iter <- (s3 - s1) / 2000; fixed <- s1 - per_iter * 1000
cat("1000 итераций:", round(s1, 1), "сек | 3000:", round(s3, 1), "сек\n")
cat("Цена итерации:", signif(per_iter, 4), "сек | подготовка дерева:", round(fixed, 1), "сек\n")

for (m in c(10000, 50000)) {
  one <- fixed + per_iter * m
  cat("Цепь", m, ": 1 дерево ~", round(one/60, 1), "мин | 800 деревьев ~",
      round(800 * one / 3600, 1), "ч на одном ядре\n")
}
g <- gc(); cat("Пик памяти R:", round(sum(g[, 6]), 0), "Mb\n")

cat("\n=== РАЗВЕДКА МЕТОК (для будущей таблицы видов) ===\n")
labs <- tr$tip.label
cat("С 'Bosmina':", sum(grepl("Bosmina", labs)),
    "| с '_cf_':", sum(grepl("_cf_", labs)), "\n")
cat("Без 'Bosmina' — примеры:\n"); print(head(labs[!grepl("Bosmina", labs)], 6))