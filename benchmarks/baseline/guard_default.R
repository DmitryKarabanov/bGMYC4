## ══ Страж пути воспроизведения 4.3.x: явный пин likelihood = bgmyc.lik ══
## С К2 умолчание обёрток — bgmyc.lik_fast; этот страж СОЗНАТЕЛЬНО пиннит
## bgmyc.lik и сверяет побитово со слепком 4.4.0 (научные поля == 4.3.x).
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
ok <- vapply(names(new), function(f) identical(snap[[f]], new[[f]]), logical(1))
print(ok); cat("ВСЁ СОВПАЛО:", all(ok), "\n")
if (!all(ok)) for (f in names(new)[!ok]) { cat("──", f, "──\n"); print(all.equal(snap[[f]], new[[f]])) }
writeLines(c(paste("version:", as.character(packageVersion("bGMYC4"))),
             "likelihood: bgmyc.lik (явный пин; путь воспроизведения 4.3.x)",
             paste(names(ok), ok), paste("ALL:", all(ok))),
           file.path(BD, "guard_default.txt"))