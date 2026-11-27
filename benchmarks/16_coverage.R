# benchmarks/16_coverage.R — измерение покрытия тестами (локально)
if (!requireNamespace("covr", quietly = TRUE)) install.packages("covr")

cov <- covr::package_coverage()   # прогоняет тесты и считает покрытие
print(cov)                        # общий процент и разбивка по файлам

zc <- covr::zero_coverage(cov)    # строки, не покрытые ни одним тестом
cat("\nФайлы с наибольшим числом непокрытых строк:\n")
if (nrow(zc) > 0) {
  print(head(sort(table(zc$filename), decreasing = TRUE), 15))
} else cat("Все строки покрыты!\n")

dir.create("benchmarks/baseline", recursive = TRUE, showWarnings = FALSE)
saveRDS(cov, "benchmarks/baseline/coverage.rds")
write.csv(zc, "benchmarks/baseline/zero_coverage.csv", row.names = FALSE)
cat("\nСохранено: benchmarks/baseline/coverage.rds и zero_coverage.csv\n")
