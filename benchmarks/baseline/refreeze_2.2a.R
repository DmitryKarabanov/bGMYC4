# 2.2a: перезаморозка B1_east10 после починки prior_check.
# Изменился ТОЛЬКО summary() (добавлены prior_check / prior_check_note).
# par / threshold_table / probmat / specprobs / rates обязаны совпасть побитово.
# meta идентична (версия уже 4.4.0). summary без prior_check == прежний.
# При любом дрейфе скрипт останавливается, НЕ перезаписывая слепок.
REPO <- "C:/GEN/bGMYC4"
BD   <- file.path(REPO, "benchmarks", "baseline")
F    <- file.path(BD, "B1_east10.rds")
LOG  <- file.path(BD, "refreeze_2.2a.txt")
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
say("Пакет: ", as.character(packageVersion("bGMYC4")),
    " | R: ", R.version.string, " | RNGkind: ", paste(RNGkind(), collapse = "/"))
say("Старт: ", format(Sys.time()))

# 0. Локальный бэкап текущего слепка до перезаписи (local_* -> в .gitignore).
BAK <- file.path(BD, "local_B1_east10_pre2.2a.rds")
if (!file.exists(BAK)) { file.copy(F, BAK); say("Бэкап создан: ", BAK) } else say("Бэкап уже есть: ", BAK)

# 1. Старый слепок и его точные аргументы.
old <- readRDS(F); a <- old$meta$args
stopifnot(old$meta$package_version == "4.4.0", old$meta$config == "B1_east10")
say("Старый слепок: 4.4.0 (до prior_check), ", old$meta$n_trees, " деревьев")

# 2. Пересчёт с теми же args / scale / seed (без смены сэмплера).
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

# 4. meta: теперь полностью идентична (версия уже 4.4.0).
say("\n── meta ──")
ok_meta <- identical(old$meta, new_meta)
say("  meta identical = ", ok_meta, " (ожидаю TRUE)")
if (!ok_meta) { say(paste(all.equal(old$meta, new_meta), collapse = "\n")); stop("СТОП: дрейф meta.") }

# 5. summary: измениться ТОЛЬКО добавлением prior_check.
say("\n── summary ──")
say("  identical(old, new) = ", identical(old$summary, new_snap$summary), " (ожидаю FALSE)")
if (identical(old$summary, new_snap$summary)) stop("СТОП: summary не изменился.")
strip_pc <- function(s) { s$prior_check <- NULL; s$prior_check_note <- NULL; s }
ok_rest <- identical(old$summary, strip_pc(new_snap$summary))
say("  summary без prior_check identical = ", ok_rest, " (ожидаю TRUE)")
if (!ok_rest) { say(paste(all.equal(old$summary, strip_pc(new_snap$summary)), collapse = "\n"))
  stop("СТОП: summary различается не только добавлением prior_check.") }
pc <- new_snap$summary$prior_check
stopifnot(!is.null(pc), setequal(names(pc), c("py", "pc", "th")))
for (nm in names(pc)) stopifnot(length(pc[[nm]]) == 9L)
stopifnot(is.integer(pc$th$post_hpd_width))
say("  prior_check добавлен (py/pc/th, по 9 полей); HPD-ширина порога = ", pc$th$post_hpd_width)
say("  note: ", new_snap$summary$prior_check_note)

# 6. Перезапись.
saveRDS(new_snap, F)
say("\nСохранено: ", F, " (", round(file.size(F) / 1e6, 2), " МБ)")
say("ГОТОВО: ", format(Sys.time()))