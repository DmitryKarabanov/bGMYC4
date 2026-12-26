## ══ Фаза 2 перезаморозки слепков B2 под 4.4.0 ══════════════════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Основание: 2.1d-2 (ESS Гейера вместо mcmcse; conv новой
## структуры). Научные поля (par/threshold_table/probmat/specprobs/rates)
## обязаны совпасть побитово; summary — только ESS; meta — только версия.
## MCC: усыновление 0.7b pooled/probmat жёсткое; conv ожидаемо отличается.
## table()-дисциплина (решение 13): multi — table(th); MCC — table(pl$par[, 3]).
## Бэкап: baseline_backup_4.3.1. Лог публичный, без меток.
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"
options(warnPartialMatchDollar = TRUE)
source(file.path(REPO, "benchmarks", "baseline", "make_baseline.R"), encoding = "UTF-8")
BK <- file.path(REPO, "benchmarks", "baseline_backup_4.3.1")
LOG <- file.path(BD, "refreeze_phase2.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("Фаза 2. Старт: ", format(Sys.time()))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
if (!dir.exists(BK)) { dir.create(BK)
  for (f in list.files(BD, full.names = TRUE)) file.copy(f, BK, recursive = TRUE) }
ensure_backup <- function(fname) { b <- file.path(BK, fname)
if (!file.exists(b)) file.copy(file.path(BD, fname), b) }

cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  exists(".ess_bulk", envir = asNamespace("bGMYC4")) })
parallel::stopCluster(cl0); stopifnot(isTRUE(okw[[1]]))
say("Проверка воркера: OK")

strip_multi  <- function(s) { s$per_tree$ESS_py <- NULL; s$per_tree$ESS_pc <- NULL
s$per_tree$ESS_th <- NULL; s }
strip_single <- function(s) { s$ESS <- NULL; s }

check_and_write <- function(old, new, fname, label, kind) {
  say("── ", label, " ──")
  hard <- c("par", "threshold_table", "probmat", "specprobs", "rates")
  ok <- vapply(hard, function(f) identical(old[[f]], new[[f]]), logical(1))
  for (f in hard) say(sprintf("  %-16s identical = %s", f, ok[[f]]))
  if (!all(ok)) { for (f in hard[!ok])
    say(paste(capture.output(all.equal(old[[f]], new[[f]])), collapse = "\n"))
    stop("СТОП: дрейф научных полей [", label, "] — не перезаписано") }
  mf <- setdiff(names(old$meta), "package_version")
  okm <- vapply(mf, function(f) identical(old$meta[[f]], new$meta[[f]]), logical(1))
  say("  meta (кроме версии) identical = ", all(okm),
      "; версия ", old$meta$package_version, " -> ", new$meta$package_version)
  if (!all(okm)) stop("СТОП: дрейф meta [", label, "]")
  strip <- if (kind == "multi") strip_multi else strip_single
  if (!identical(strip(old$summary), strip(new$summary)))
    stop("СТОП: summary различается не только ESS [", label, "]")
  say("  summary: изменён только ESS")
  if (kind == "multi") {
    ec <- c("ESS_py", "ESS_pc", "ESS_th")
    say("  ESS медианы: ", paste(round(apply(old$summary$per_tree[, ec], 2, median), 1), collapse = " / "),
        " -> ", paste(round(apply(new$summary$per_tree[, ec], 2, median), 1), collapse = " / "))
  } else {
    say("  ESS: ", paste(round(old$summary$ESS, 1), collapse = " / "),
        " -> ", paste(round(new$summary$ESS, 1), collapse = " / "))
    say("  conv R̂: ", paste(round(old$conv$rhat, 4), collapse = "/"),
        " -> ", paste(round(new$conv$rhat, 4), collapse = "/"))
    say("  conv ESS: ", paste(round(old$conv$ess_total, 0), collapse = "/"),
        " -> bulk ", paste(round(new$conv$ess_bulk, 0), collapse = "/"))
  }
  ensure_backup(fname)
  saveRDS(new, file.path(BD, fname))
  say("  ПЕРЕЗАПИСАН: ", fname, " (", round(file.size(file.path(BD, fname)) / 1e6, 1), " МБ)")
}
add_tim <- function(config, cores, t0) {
  tim <- data.frame(config = config, mode = "full", phase = "refreeze_wall",
                    seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")), cores = cores,
                    head = substr(.head(), 1, 7), when = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  .append_timings(tim, "refreeze_440")
}

# ── 1. B2_100_hap: усыновление staging из 2.1g (без MCMC) ──
say("\n══ B2_100_hap: усыновление staging ══")
old <- readRDS(.file("B2_100_hap", "full"))
st  <- readRDS(file.path(BD, "local_B2_100_hap_staged_440.rds"))
stopifnot(st$meta$package_version == "4.4.0")
ep <- vapply(st$par, function(p) bGMYC4:::.ess_bulk(p[, 1]), numeric(1))
ec2 <- vapply(st$par, function(p) bGMYC4:::.ess_bulk(p[, 2]), numeric(1))
et <- vapply(st$par, function(p) bGMYC4:::.ess_bulk(p[, 3]), numeric(1))
stopifnot(identical(ep, st$summary$per_tree$ESS_py),
          identical(ec2, st$summary$per_tree$ESS_pc),
          identical(et, st$summary$per_tree$ESS_th))
med <- apply(st$summary$per_tree[, c("ESS_py", "ESS_pc", "ESS_th")], 2, median)
stopifnot(all(abs(med - c(622.2, 494.1, 492.2)) < 0.05))
say("  ESS в staging = пересчёт из par; медианы совпали с якорем 2.1g")
t0 <- Sys.time()
check_and_write(old, st, "B2_100_hap.rds", "B2_100_hap (staging)", "multi")
add_tim("B2_100_hap", old$meta$args$cores, t0)

# ── 2. MCC: 220, затем 601 ──
for (tag in c("220", "601")) {
  say("\n══ B2_MCC_", tag, " ══")
  fname <- paste0("B2_MCC_", tag, ".rds")
  old <- readRDS(file.path(BD, fname))
  cf <- .mcc_cfg(tag); a <- cf$args
  stopifnot(identical(cf$scale, old$meta$scale), identical(a, old$meta$args))
  t0 <- Sys.time()
  ch <- suppressMessages(bgmyc.chains(cf$tree, mcmc = a$mcmc, burnin = a$burnin,
                                      thinning = a$thinning, py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2,
                                      t1 = a$t1, t2 = a$t2, scale = cf$scale, start = a$start,
                                      nchains = a$nchains, seed = a$seed, cores = a$cores, dispersed = a$dispersed))
  pl <- bgmyc.pool(ch)
  say("  усыновление 0.7b: pooled identical = ", identical(pl, cf$old$pooled))
  if (!identical(pl, cf$old$pooled)) stop("СТОП: pooled не совпал с 0.7b [MCC", tag, "]")
  pm <- spec.probmat(pl)
  say("  усыновление 0.7b: probmat identical = ", identical(pm, cf$old$pm))
  if (!identical(pm, cf$old$pm)) stop("СТОП: probmat не совпал с 0.7b [MCC", tag, "]")
  cv <- bgmyc.convergence(ch)
  new <- old
  new$meta$package_version <- as.character(packageVersion("bGMYC4"))
  new$par <- pl$par
  new$threshold_table <- table(pl$par[, 3])
  new$probmat <- pm
  new$specprobs <- bgmyc.spec(pl)$specprobs
  new$summary <- summary(pl)
  new$rates <- suppressMessages(checkrates(pl))
  new$conv <- cv
  check_and_write(old, new, fname, paste0("B2_MCC_", tag), "mcc")
  add_tim(paste0("B2_MCC_", tag), a$cores, t0)
}

# ── 3. Multiphylo: B2_100_full, затем B2_800_hap ──
for (nm in c("B2_100_full", "B2_800_hap")) {
  say("\n══ ", nm, " ══")
  fname <- paste0(nm, ".rds")
  old <- readRDS(.file(nm, "full"))
  cf <- cfg(nm, "full"); a <- cf$args
  stopifnot(identical(cf$scale, old$meta$scale), identical(a, old$meta$args),
            length(cf$trees) == old$meta$n_trees,
            setequal(cf$trees[[1]]$tip.label, old$meta$tip_labels))
  t0 <- Sys.time()
  res <- suppressMessages(bgmyc.multiphylo(cf$trees, mcmc = a$mcmc, burnin = a$burnin,
                                           thinning = a$thinning, py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2,
                                           t1 = a$t1, t2 = a$t2, scale = cf$scale, start = a$start, cores = a$cores, seed = a$seed))
  th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)
  new <- old
  new$meta$package_version <- as.character(packageVersion("bGMYC4"))
  new$par <- lapply(res, function(r) r$par)
  new$threshold_table <- table(th)
  new$probmat <- spec.probmat(res)
  new$specprobs <- bgmyc.spec(res)$specprobs
  new$summary <- summary(res)
  new$rates <- suppressMessages(checkrates(res))
  check_and_write(old, new, fname, nm, "multi")
  add_tim(nm, a$cores, t0)
}

# ── 4. Паспорт и замок ──
say("\n══ Паспорт и renv.lock ══")
tryCatch({ write_passport(); say("Паспорт обновлён") },
         error = function(e) say("Паспорт: ОШИБКА — ", conditionMessage(e)))
tryCatch({ make_lock(); say("renv.lock обновлён") },
         error = function(e) say("renv.lock: ОШИБКА — ", conditionMessage(e)))
say("ФАЗА 2 ЗАВЕРШЕНА: ", format(Sys.time()))