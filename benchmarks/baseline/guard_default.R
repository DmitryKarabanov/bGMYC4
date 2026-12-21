## ══ Страж пути воспроизведения 4.3.x: явный пин likelihood = bgmyc.lik ══
## С К2 умолчание обёрток — bgmyc.lik_fast; страж СОЗНАТЕЛЬНО пиннит bgmyc.lik
## и сверяет научные поля со слепком 4.4.0 (== 4.3.x).
## К3 (вариант a, объявлено 18.12): rates — допуск 1e-8 отн. (checkrates считает λ
## внутренним кодом, пин lik его не защищает); остальные 6 полей — identical.
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "baseline")
suppressPackageStartupMessages(library(bGMYC4))
cat("Версия пакета:", as.character(packageVersion("bGMYC4")), "\n")
snap <- readRDS(file.path(BD, "B1_east10.rds")); a <- snap$meta$args
data(east10, package = "bGMYC4")
res <- suppressMessages(bgmyc.multiphylo(east10, mcmc = a$mcmc, burnin = a$burnin,
                                         thinning = a$thinning, py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2,
                                         t1 = a$t1, t2 = a$t2, scale = snap$meta$scale, start = a$start,
                                         cores = a$cores, seed = a$seed,
                                         likelihood = bgmyc.lik))
th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)
new <- list(
  par = lapply(res, function(r) r$par),
  threshold_table = table(th),
  probmat = spec.probmat(res),
  specprobs = bgmyc.spec(res)$specprobs,
  summary = summary(res),
  rates = suppressMessages(checkrates(res)))
## К3: rates — all.equal tolerance=1e-8 (вариант a); остальные поля — identical
ok <- vapply(names(new), function(f) {
  if (f == "rates") isTRUE(all.equal(snap[[f]], new[[f]], tolerance = 1e-8))
  else identical(snap[[f]], new[[f]])
}, logical(1))
print(ok); cat("ВСЁ СОВПАЛО:", all(ok), "\n")
## наблюдаемый max по rates (решение 18.12: фиксируем max, не только «прошло»)
stopifnot(identical(is.na(snap$rates), is.na(new$rates)))
dr  <- abs(snap$rates - new$rates)
rel <- dr / pmax(abs(snap$rates), abs(new$rates)); rel[is.na(rel)] <- 0
rmaxabs <- max(dr, na.rm = TRUE); rmaxrel <- max(rel, na.rm = TRUE)
cat("rates max|d| =", format(rmaxabs, scientific = TRUE),
    "| max rel =", format(rmaxrel, scientific = TRUE), "\n")
if (!all(ok)) for (f in names(new)[!ok]) { cat("--", f, "--\n"); print(all.equal(snap[[f]], new[[f]])) }
writeLines(c(paste("version:", as.character(packageVersion("bGMYC4"))),
             "likelihood: bgmyc.lik (явный пин; путь воспроизведения 4.3.x)",
             "rates: all.equal tolerance=1e-8 (K3, variant a); other fields identical",
             paste("rates max|d|:", format(rmaxabs, scientific = TRUE),
                   "max rel:", format(rmaxrel, scientific = TRUE)),
             paste(names(ok), ok), paste("ALL:", all(ok))),
           file.path(BD, "guard_default.txt"))