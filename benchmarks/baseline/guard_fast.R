## ══ Страж УМОЛЧАНИЯ (К2): likelihood СОЗНАТЕЛЬНО НЕ пиннится ══
## Зеркало guard_default.R. Тот проверяет путь воспроизведения 4.3.x (пин bgmyc.lik),
## этот — что путь ПО УМОЛЧАНИЮ (bgmyc.lik_fast с К2) воспроизводит научные поля
## слепка 4.4.0 в ОБЪЯВЛЕННЫХ допусках:
##   par[,1:3], threshold_table, probmat, specprobs, summary — identical;
##   accept — identical, если заморожен в слепке;
##   logpost (par[,4]) — max|Δ| <= 1e-12 (К2, NEWS 4.4.0);
##   rates — all.equal tolerance = 1e-8 (К3, вариант a).
## Данные только публичные (B1_east10.rds в репо) → запускается кем угодно, в т.ч. перед слиянием.
## Отчёт: benchmarks/baseline/guard_fast.txt, гейт-строки ^имя (TRUE|FALSE)$.
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
cat("Версия пакета:", as.character(packageVersion("bGMYC4")), "\n")
cat("Умолчание multiphylo:", deparse(formals(bgmyc.multiphylo)$likelihood), "\n")
snap <- readRDS(file.path(BD, "B1_east10.rds")); a <- snap[["meta"]][["args"]]
data(east10, package = "bGMYC4")

## likelihood НЕ передаём — предмет проверки именно умолчание
el <- system.time(res <- suppressMessages(bgmyc.multiphylo(east10,
                                                           mcmc = a$mcmc, burnin = a$burnin, thinning = a$thinning,
                                                           py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2, t1 = a$t1, t2 = a$t2,
                                                           scale = snap[["meta"]][["scale"]], start = a$start,
                                                           cores = a$cores, seed = a$seed)))[["elapsed"]]

th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)   # имя th важно для table()
new <- list(
  par13           = lapply(res, function(r) unname(r$par[, 1:3])),
  threshold_table = table(th),
  probmat         = spec.probmat(res),
  specprobs       = bgmyc.spec(res)$specprobs,
  summary         = summary(res),
  rates           = suppressMessages(checkrates(res)))
old13 <- lapply(snap[["par"]], function(m) unname(m[, 1:3]))

ok <- vapply(names(new), function(f) {
  if (f == "par13") identical(old13, new[["par13"]])
  else if (f == "rates") isTRUE(all.equal(snap[["rates"]], new[["rates"]], tolerance = 1e-8))
  else identical(snap[[f]], new[[f]])
}, logical(1))

## logpost — объявленный допуск К2; наблюдаемый max фиксируем
lp_old <- unlist(lapply(snap[["par"]], function(m) m[, 4]), use.names = FALSE)
lp_new <- unlist(lapply(res, function(r) r$par[, 4]), use.names = FALSE)
stopifnot(length(lp_old) == length(lp_new), length(lp_old) > 0L)
lpmax <- max(abs(lp_old - lp_new))
ok <- c(ok, logpost = lpmax <= 1e-12)

## accept — только если заморожен (ROADMAP 0.2 его в списке полей не называет)
has_acc <- !is.null(snap[["accept"]])
if (has_acc)
  ok <- c(ok, accept = identical(snap[["accept"]], lapply(res, function(r) r[["accept"]])))

## наблюдаемый max по rates (решение 18.12: фиксируем max, не только «прошло»)
stopifnot(identical(is.na(snap[["rates"]]), is.na(new[["rates"]])))
dr <- abs(snap[["rates"]] - new[["rates"]])
rel <- dr / pmax(abs(snap[["rates"]]), abs(new[["rates"]])); rel[is.na(rel)] <- 0
rmaxabs <- max(dr, na.rm = TRUE); rmaxrel <- max(rel, na.rm = TRUE)

print(ok)
cat("logpost max|d| =", format(lpmax, scientific = TRUE),
    "| rates max|d| =", format(rmaxabs, scientific = TRUE),
    "| max rel =", format(rmaxrel, scientific = TRUE), "\n")
cat("accept проверялся:", has_acc, "| время:", sprintf("%.1f", el), "с\n")
cat("ВСЁ СОВПАЛО:", all(ok), "\n")
if (!all(ok)) for (f in names(ok)[!ok]) {
  cat("--", f, "--\n")
  if (f == "par13") print(all.equal(old13, new[["par13"]]))
  else if (f == "logpost") cat("max|d| =", format(lpmax, scientific = TRUE), "\n")
  else if (f != "accept") print(all.equal(snap[[f]], new[[f]]))
}

fg <- file.path(BD, "guard_fast.txt")
writeLines(c(
  paste("version:", as.character(packageVersion("bGMYC4"))),
  paste("default likelihood:", deparse(formals(bgmyc.multiphylo)$likelihood)),
  "likelihood: NOT pinned (guards the default, K2)",
  "tolerances: par13/threshold_table/probmat/specprobs/summary identical; logpost <= 1e-12 (K2); rates all.equal 1e-8 (K3a)",
  paste("logpost max|d|:", format(lpmax, scientific = TRUE)),
  paste("rates max|d|:", format(rmaxabs, scientific = TRUE),
        "max rel:", format(rmaxrel, scientific = TRUE)),
  paste("accept checked:", has_acc),
  paste("elapsed s:", sprintf("%.1f", el)),
  paste(names(ok), ok),
  paste("ALL:", all(ok))), fg, useBytes = TRUE)

## самопроверка отчёта: строгий шаблон, число строк == числу гейтов
tx <- readLines(fg)
mm <- regmatches(tx, regexec("^([A-Za-z0-9_]+) (TRUE|FALSE)$", tx))
got <- vapply(mm[lengths(mm) == 3L], function(z) z[2L], character(1))
stopifnot(length(got) == length(ok), setequal(got, names(ok)))
if (!all(ok)) stop("GUARD_FAST НЕ ПРОЙДЕН: ", paste(names(ok)[!ok], collapse = ", "))
cat("GUARD_FAST ПРОЙДЕН (", length(ok), " гейтов)\n", sep = "")