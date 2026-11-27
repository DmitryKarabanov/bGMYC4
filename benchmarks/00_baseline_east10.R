# benchmarks/00_baseline_east10.R  (версия 2)
library(bGMYC4)
data(east10)
dir.create("benchmarks/baseline", recursive = TRUE, showWarnings = FALSE)

# один прогон: засекаем ТОЛЬКО вычисления MCMC (без загрузки пакетов/данных)
run_once <- function() {
  set.seed(42)
  tt <- system.time(
    res <- bgmyc.multiphylo(east10, mcmc = 10000, burnin = 1000,
                            thinning = 100, cores = 1, seed = 42)
  )
  list(res = res, pm = spec.probmat(res), sp = bgmyc.spec(res),
       compute_sec = unname(tt["elapsed"]))
}

A <- run_once(); B <- run_once(); C <- run_once()   # 3 независимых прогона, один seed

# ЧЕСТНАЯ проверка: сравниваем матрицы РАЗНЫХ прогонов
times <- c(A$compute_sec, B$compute_sec, C$compute_sec)
repro <- identical(A$pm, B$pm) && identical(B$pm, C$pm)
cat("Воспроизводимость (3 прогона, seed=42):", repro, "\n")
cat("Время вычислений, сек:", round(times, 1), "| медиана:", round(median(times), 1), "\n")

# эталон сохраняем из прогона A
saveRDS(A$res, "benchmarks/baseline/east10_res.rds")
saveRDS(A$pm,  "benchmarks/baseline/east10_probmat.rds")
saveRDS(A$sp,  "benchmarks/baseline/east10_spec.rds")
saveRDS(list(date = Sys.time(), compute_sec = times, median_sec = median(times),
             reproducible = repro, seed = 42,
             settings = "mcmc=10000,burnin=1000,thinning=100,cores=1",
             system = Sys.info(), session = sessionInfo()),
        "benchmarks/baseline/east10_meta.rds")
cat("Готово. Эталон и мета сохранены в benchmarks/baseline/\n")