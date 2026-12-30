# 2.1d-2, фаза 1: перезаморозка слепка B1_east10.
# ESS в summary() теперь Гейера (.ess_bulk) вместо mcmcse; версия 4.3.1 -> 4.4.0.
# Всё остальное (par / threshold_table / probmat / specprobs / rates) обязано
# совпасть побитово: сэмплер и постобработка в 4.4.0 не менялись.
# При любом дрейфе скрипт останавливается, НЕ перезаписывая слепок.

REPO <- "C:/GEN/bGMYC4"
BD   <- file.path(REPO, "benchmarks", "baseline")
F    <- file.path(BD, "B1_east10.rds")
LOG  <- file.path(BD, "refreeze_2.1d2.txt")
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }

suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
say("Пакет: ", as.character(packageVersion("bGMYC4")),
    " | R: ", R.version.string, " | RNGkind: ", paste(RNGkind(), collapse = "/"))
say("Старт: ", format(Sys.time()))

# 0. Одноразовый бэкап всей папки baseline.
BK <- file.path(REPO, "benchmarks", "baseline_backup_4.3.1")
if (!dir.exists(BK)) {
  dir.create(BK, recursive = TRUE)
  for (f in list.files(BD, full.names = TRUE)) file.copy(f, BK, recursive = TRUE)
  say("Бэкап создан: ", BK)
} else say("Бэкап уже есть: ", BK)

# 1. Старый слепок и его точные аргументы.
old <- readRDS(F); a <- old$meta$args
stopifnot(old$meta$package_version == "4.3.1", old$meta$config == "B1_east10")
say("Старый слепок: 4.3.1, ", old$meta$n_trees, " деревьев")

# 2. Пересчёт с теми же args / scale / seed.
data(east10, package = "bGMYC4")
res <- suppressMessages(bgmyc.multiphylo(east10, mcmc = a$mcmc, burnin = a$burnin,
                                         thinning = a$thinning, py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2,
                                         t1 = a$t1, t2 = a$t2, scale = old$meta$scale, start = a$start,
                                         cores = a$cores, seed = a$seed))
th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)

new_meta <- list(config = old$meta$config, mode = old$meta$mode,
                 package_version = as.character(packageVersion("bGMYC4")),
                 args = a, scale = old$meta$scale, n_trees = old$meta$n_trees,
                 idx100 = old$meta$idx100, tip_labels = old$meta$tip_labels)
new_snap <- list(meta = new_meta,
                 par = lapply(res, function(r) r$par),
                 threshold_table = table(th),
                 probmat = spec.probmat(res),
                 specprobs = bgmyc.spec(res)$specprobs,
                 summary = summary(res),
                 rates = suppressMessages(checkrates(res)))

# 3. Научные поля: обязаны совпасть побитово.
hard <- c("par", "threshold_table", "probmat", "specprobs", "rates")
ok_hard <- vapply(hard, function(f) identical(old[[f]], new_snap[[f]]), logical(1))
say("\n── Научные поля (обязаны совпасть побитово) ──")
for (f in hard) say(sprintf("  %-16s identical = %s", f, ok_hard[[f]]))
if (!all(ok_hard)) {
  for (f in hard[!ok_hard]) { say("── ", f, " ──")
    say(paste(all.equal(old[[f]], new_snap[[f]]), collapse = "\n")) }
  stop("СТОП: дрейф научных полей — слепок НЕ перезаписан.")
}

# 4. meta: всё идентично, кроме package_version.
say("\n── meta ──")
mf <- setdiff(names(old$meta), "package_version")
ok_meta <- vapply(mf, function(f) identical(old$meta[[f]], new_meta[[f]]), logical(1))
for (f in mf) say(sprintf("  meta$%-16s identical = %s", f, ok_meta[[f]]))
say("  meta$package_version: ", old$meta$package_version, " -> ", new_meta$package_version)
if (!all(ok_meta)) stop("СТОП: дрейф meta (кроме package_version).")

# 5. summary: обязан измениться, и ТОЛЬКО в ESS-колонках.
say("\n── summary ──")
say("  identical(old, new) = ", identical(old$summary, new_snap$summary), " (ожидаю FALSE)")
if (identical(old$summary, new_snap$summary)) stop("СТОП: summary не изменился.")
strip_ess <- function(s) {
  s$per_tree$ESS_py <- NULL
  s$per_tree$ESS_pc <- NULL
  s$per_tree$ESS_th <- NULL
  s
}
ok_rest <- identical(strip_ess(old$summary), strip_ess(new_snap$summary))
say("  summary без ESS-колонок identical = ", ok_rest, " (ожидаю TRUE)")
if (!ok_rest) {
  say(paste(all.equal(strip_ess(old$summary), strip_ess(new_snap$summary)), collapse = "\n"))
  stop("СТОП: summary различается не только в ESS.")
}
ec <- c("ESS_py", "ESS_pc", "ESS_th")
say("  ESS медианы (старый, mcmcse): ", paste(round(apply(old$summary$per_tree[, ec], 2, median), 1), collapse = " / "))
say("  ESS медианы (новый, Geyer):   ", paste(round(apply(new_snap$summary$per_tree[, ec], 2, median), 1), collapse = " / "))

# 6. Перезапись.
saveRDS(new_snap, F)
say("\nСохранено: ", F, " (", round(file.size(F) / 1e6, 2), " МБ)")
say("ГОТОВО: ", format(Sys.time()))