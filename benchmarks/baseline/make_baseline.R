## ══ 0.2 · make_baseline.R — единый прогон эталонного слепка ══════════
## source("C:/GEN/bGMYC4/benchmarks/baseline/make_baseline.R", encoding = "UTF-8")
## Пакет НЕ меняется. Время и хеш коммита — только в timings.csv/паспорте, не в слепках.
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "baseline")
DIRB <- file.path(REPO, "benchmarks", "bosmina"); DATA <- "C:/GEN/bosmina_data"
suppressPackageStartupMessages(library(bGMYC4))

.git  <- function(...) { r <- suppressWarnings(try(system2("git", c("-C", REPO, ...),
                                                           stdout = TRUE, stderr = TRUE), silent = TRUE)); if (inherits(r, "try-error")) NA_character_ else r }
.head <- function() .git("rev-parse", "HEAD")[1]
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
h <- .head()
st <- .git("status", "--porcelain")
if (length(st) && any(nzchar(st)))
  message("ВНИМАНИЕ: ", length(st), " изменённых файлов в рабочей директории — ",
          "слепок будет привязан к незакоммиченному коду.")

## Канонические контрольные суммы входов (аудит 01.12.2026)
MD5 <- c("Bosmina.trees" = "ebebabb1b324eee071a7ac3d8ddfe635",
         "trees_collapsed_800.rds" = "50b6f9dd71f317da42fdcccc7785649b",
         "mcc_comparison.rds" = "69f5df6e9d277d9b8d4727f15d7c8c41",
         "haplotypes.csv" = "edb2b8b5a59cddbe69c6d3b685d734b3",
         "mcc_full.rds" = "0b35d8cbae9d92199ad04b8c6d433288",
         "mcc_collapsed.rds" = "127c990321a98465fce25e872c08a87b")
.check_md5 <- function(path, key) {
  m <- unname(tools::md5sum(path))
  if (!identical(m, MD5[[key]])) stop("md5 не совпал: ", path, " (ожидался ", MD5[[key]], ")")
}

## Точные scale: Bosmina — из mcc_comparison.rds (аудит), B1 — настройка (tune_B1.txt)
SCALE <- list(B1_east10 = c(3.410213417155656, 4.273916906120883, 10.818436474120736),
              full601   = c(1.0007751753063707, 62.128037815637931, 10.818436474120743),
              hap220    = c(3.1250226828681691, 6.5613566085664425, 13.780461556085907))
IDX100 <- as.integer(round(seq(1, 800, length.out = 100)))
stopifnot(length(IDX100) == 100L, !anyDuplicated(IDX100))
.stub <- function(data, ...) NULL          # пустой сэмплер для холостого замера

## Полные 800 деревьев (601 типс): построить один раз, сохранить локально
ensure_full800 <- function() {
  f <- file.path(DIRB, "trees_full_800.rds")
  if (file.exists(f)) return(invisible(readRDS(f)))
  .check_md5(file.path(DATA, "Bosmina.trees"), "Bosmina.trees")
  .check_md5(file.path(DIRB, "mcc_full.rds"), "mcc_full.rds")
  mcc <- readRDS(file.path(DIRB, "mcc_full.rds"))
  trs <- ape::read.nexus(file.path(DATA, "Bosmina.trees"))[-1]   # без STATE_0
  trs <- trs[201:1000]                                           # отжиг: индексы 202–1001
  og  <- setdiff(trs[[1]]$tip.label, mcc$tip.label)
  stopifnot(length(og) == 3L, all(grepl("Bosminopsis", og)))
  trs <- lapply(trs, function(t) ape::drop.tip(t, og)); class(trs) <- "multiPhylo"
  stopifnot(all(vapply(trs, function(t) setequal(t$tip.label, mcc$tip.label), logical(1))))
  saveRDS(trs, f)
  message("trees_full_800.rds создан: ", length(trs), " деревьев; md5=", unname(tools::md5sum(f)))
  invisible(trs)
}
.hap800 <- function() { .check_md5(file.path(DIRB, "trees_collapsed_800.rds"),
                                   "trees_collapsed_800.rds")
  readRDS(file.path(DIRB, "trees_collapsed_800.rds")) }

cfg <- function(name, mode) {
  full <- mode == "full"
  a <- list(mcmc = if (full) 50000 else 2000, burnin = if (full) 5000 else 200,
            thinning = if (full) 50 else 20, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
            t1 = 2, t2 = NULL, start = NULL, seed = 42, cores = 16)
  if (name == "B1_east10") { data(east10, package = "bGMYC4", envir = environment())
    trees <- east10; sc <- SCALE$B1_east10; idx <- NULL
  } else if (name == "B2_100_full") { trees <- ensure_full800()[IDX100]; sc <- SCALE$full601; idx <- IDX100
  } else if (name == "B2_100_hap")  { trees <- .hap800()[IDX100];        sc <- SCALE$hap220;  idx <- IDX100
  } else if (name == "B2_800_hap")  { trees <- .hap800();                sc <- SCALE$hap220;  idx <- NULL
  } else stop("Неизвестная конфигурация: ", name)
  list(name = name, mode = mode, trees = trees, scale = sc, idx = idx, args = a)
}

.produce <- function(name, mode) {
  cf <- cfg(name, mode); tr <- cf$trees; a <- cf$args
  message("── ", name, " [", mode, "]: ", length(tr), " деревьев, ",
          length(tr[[1]]$tip.label), " типсов ──")
  run <- function(sampler) bgmyc.multiphylo(tr, mcmc = a$mcmc, burnin = a$burnin,
                                            thinning = a$thinning, py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2,
                                            t1 = a$t1, t2 = a$t2, scale = cf$scale, start = a$start,
                                            sampler = sampler, cores = a$cores, seed = a$seed)
  t_prep <- system.time(invisible(run(.stub)))[["elapsed"]]        # B0 + подготовка данных
  t_run  <- system.time(res <- run(bgmyc.gibbs))[["elapsed"]]      # сэмплер (полный прогон)
  t_pm <- system.time(pm <- spec.probmat(res))[["elapsed"]]
  t_sp <- system.time(sp <- bgmyc.spec(res))[["elapsed"]]
  t_su <- system.time(su <- summary(res))[["elapsed"]]
  t_ra <- system.time(ra <- suppressMessages(checkrates(res)))[["elapsed"]]
  th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)
  snap <- list(meta = list(config = name, mode = mode,
                           package_version = as.character(packageVersion("bGMYC4")),
                           args = a, scale = cf$scale, n_trees = length(tr), idx100 = cf$idx,
                           tip_labels = tr[[1]]$tip.label),
               par = lapply(res, function(r) r$par), threshold_table = table(th),
               probmat = pm, specprobs = sp$specprobs, summary = su, rates = ra)
  tim <- data.frame(config = name, mode = mode,
                    phase = c("prep_dry","mcmc_total","sampler_est","probmat","spec","summary","checkrates","wall_total"),
                    seconds = c(t_prep, t_run, max(0, t_run - t_prep), t_pm, t_sp, t_su, t_ra,
                                t_run + t_pm + t_sp + t_su + t_ra),
                    cores = a$cores, head = substr(.head(), 1, 7),
                    when = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  list(snap = snap, tim = tim)
}
.file <- function(name, mode) file.path(BD, paste0(if (mode == "smoke") "smoke_" else "", name, ".rds"))
.append_timings <- function(tim, run) { tim$run <- run; f <- file.path(BD, "timings.csv")
write.table(tim, f, sep = ",", row.names = FALSE, col.names = !file.exists(f),
            append = TRUE, quote = TRUE) }

run_config <- function(name, mode = "full") {
  p <- .produce(name, mode); saveRDS(p$snap, .file(name, mode))
  .append_timings(p$tim, "primary"); s <- p$snap$summary
  message("Слепок: ", .file(name, mode), " (", round(file.size(.file(name, mode))/1e6, 1), " МБ)",
          "; порог ", round(s$threshold["mean"], 2), " HPD [", s$threshold["hpd_lo"], ", ",
          s$threshold["hpd_hi"], "]; wall ", round(p$tim$seconds[p$tim$phase == "wall_total"], 1), " с")
  invisible(p$snap)
}
verify_config <- function(name, mode = "full") {
  old <- readRDS(.file(name, mode)); p <- .produce(name, mode)
  ok <- identical(old, p$snap); .append_timings(p$tim, "verify")
  message("identical(old, new) = ", ok, "  [", name, ", ", mode, "]")
  if (!ok) message(paste(all.equal(old, p$snap), collapse = "\n"))
  stopifnot(ok); invisible(ok)
}

make_lock <- function() {
  ## Замок пишем во ВРЕМЕННУЮ папку: renv не трогает репозиторий.
  options(renv.consent = TRUE)
  try(renv::consent(provided = TRUE), silent = TRUE)
  tmp <- tempfile("renvlock_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  renv::snapshot(project = tmp, library = .libPaths(),
# bGMYC4 исключён: ставится из локальных исходников, renv не знает источника;
# его состояние фиксируется версией и коммитом в паспорте.
packages = c("ape", "aricode", "posterior", "renv"),
                 lockfile = file.path(tmp, "renv.lock"), prompt = FALSE)
  if (!file.exists(file.path(tmp, "renv.lock")))
    stop("renv.lock не создан во временной папке")
  file.copy(file.path(tmp, "renv.lock"), file.path(BD, "renv.lock"), overwrite = TRUE)
  message("renv.lock: ", file.path(BD, "renv.lock"))
}

write_passport <- function() {
  si <- capture.output(sessionInfo())
  mf <- c(file.path(DATA, c("Bosmina.fasta","Bosmina.tree","Bosmina.trees")),
          file.path(DIRB, c("mcc_full.rds","mcc_collapsed.rds","trees_collapsed_800.rds",
                            "trees_full_800.rds","mcc_comparison.rds","haplotypes.csv")))
  mf <- mf[file.exists(mf)]
  L <- c("# Паспорт среды эталонного слепка 0.2 (bGMYC4)",
         paste0("Сгенерирован: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " (Europe/Moscow)"),
         paste0("Коммит: ", .head()),
         paste0("R: ", R.version.string, "; RNGkind: ", paste(RNGkind(), collapse = " / ")),
         "Подпотоки: L'Ecuyer-CMRG, seed 42, nextRNGStream на индекс дерева (внутри multiphylo/chains).",
         "ОС: Windows 11 x64 build 26100 (Sys.info() на Windows 11 занижает до «10»).",
         paste0("Ядер: ", parallel::detectCores(), "; воркеров: 16."),
         paste0("bGMYC4 ", packageVersion("bGMYC4"), " (CRAN; код == репозиторий, сверено 01.12.2026);",
                " ape ", packageVersion("ape"), "; aricode ", packageVersion("aricode"), "; renv ", packageVersion("renv")),
         paste0("BLAS: встроенный эталонный R (extSoftVersion()[\"BLAS\"] = \"\"); LAPACK ", La_version()),
         "", "## Конфигурации и точные scale",
         paste0("B1_east10: ", paste(sprintf("%.17g", SCALE$B1_east10), collapse = " / ")),
         paste0("601 (B2-MCC, B2-100-full): ", paste(sprintf("%.17g", SCALE$full601), collapse = " / ")),
         paste0("220 (B2-MCC, B2-100-hap, B2-800-hap): ", paste(sprintf("%.17g", SCALE$hap220), collapse = " / ")),
         paste0("IDX100 = round(seq(1, 800, length.out = 100)): ", paste(IDX100, collapse = ",")),
         "Отжиг Bosmina: индексы 202–1001 исходного файла (800 деревьев); поднабор 100 — IDX100, общий для full и hap.",
         "B2-MCC: усыновлены прогоны 0.7b (4 цепи × 50000, seed 42, cores 4, dispersed), проверка перепрогоном.",
         "", "## Метод замера времени",
         "prep_dry — холостой прогон multiphylo с пустым сэмплером (подготовка данных + накладные расходы кластера);",
         "sampler_est = mcmc_total − prep_dry (оценка); wall_total = mcmc_total + постобработка.",
         "Слепки не содержат дат и хешей коммита — они живут здесь и в timings.csv.",
         "", "## Контрольные суммы входов", paste0(unname(tools::md5sum(mf)), "  ", mf),
         "", "## Публикация (renv.lock фиксирует сторонние зависимости (ape, aricode, posterior, renv); bGMYC4 ставится из локальных исходников — его состояние задано версией и коммитом выше.)",
         "Публичны: make_baseline.R, README.md, renv.lock, timings.csv, B1_east10.rds, логи.",
         "Слепки B2 (деревья и метки неопубликованного набора) — строго локально (.gitignore).",
         "", "## sessionInfo()", si)
  writeLines(L, file.path(BD, "README.md"), useBytes = TRUE)
  message("Паспорт: ", file.path(BD, "README.md"))
}
message("make_baseline.R загружен. HEAD = ", substr(.head(), 1, 7))

## ══ 0.2 · Шаг 6. B2-MCC: усыновление прогонов 0.7b + проверочный перепрогон ══
.mcc_cfg <- function(tag) {
  stopifnot(tag %in% c("601", "220"))
  .check_md5(file.path(DIRB, "mcc_comparison.rds"), "mcc_comparison.rds")
  res <- readRDS(file.path(DIRB, "mcc_comparison.rds"))
  if (tag == "601") {
    .check_md5(file.path(DIRB, "mcc_full.rds"), "mcc_full.rds")
    tr <- readRDS(file.path(DIRB, "mcc_full.rds")); sc <- res$scale_full; old <- res$full
  } else {
    .check_md5(file.path(DIRB, "mcc_collapsed.rds"), "mcc_collapsed.rds")
    tr <- readRDS(file.path(DIRB, "mcc_collapsed.rds")); sc <- res$scale_col; old <- res$collapsed
  }
  list(tree = tr, scale = sc, old = old,
       args = list(mcmc = 50000, burnin = 5000, thinning = 50, py1 = 0, py2 = 1.5,
                   pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL, start = NULL,
                   seed = 42, cores = 4, nchains = 4L, dispersed = TRUE))
}
.produce_mcc <- function(tag) {
  cf <- .mcc_cfg(tag); a <- cf$args
  message("── B2_MCC_", tag, " [full]: 4 цепи × 50000, cores 4, dispersed ──")
  t_ch <- system.time(ch <- suppressMessages(bgmyc.chains(cf$tree,
                                                          mcmc = a$mcmc, burnin = a$burnin, thinning = a$thinning,
                                                          py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2, t1 = a$t1, t2 = a$t2,
                                                          scale = cf$scale, start = a$start, nchains = a$nchains, seed = a$seed,
                                                          cores = a$cores, dispersed = a$dispersed)))[["elapsed"]]
  t_pl <- system.time(pl <- bgmyc.pool(ch))[["elapsed"]]
  cv <- bgmyc.convergence(ch)
  ok_par <- identical(pl, cf$old$pooled)          # усыновление: цепи 0.7b до бита
  t_pm <- system.time(pm <- spec.probmat(pl))[["elapsed"]]
  ok_pm  <- identical(pm, cf$old$pm)
  ok_cv  <- identical(cv, cf$old$conv)
  t_sp <- system.time(sp <- bgmyc.spec(pl))[["elapsed"]]
  t_su <- system.time(su <- summary(pl))[["elapsed"]]
  t_ra <- system.time(ra <- checkrates(pl))[["elapsed"]]
  snap <- list(meta = list(config = paste0("B2_MCC_", tag), mode = "full",
                           kind = "MCC, 4 цепи объединены (bgmyc.pool)",
                           package_version = as.character(packageVersion("bGMYC4")),
                           args = a, scale = cf$scale, n_trees = 1L, idx100 = NULL,
                           tip_labels = cf$tree$tip.label),
               par = pl$par, threshold_table = table(pl$par[, 3]),
               probmat = pm, specprobs = sp$specprobs, summary = su, rates = ra, conv = cv)
  tim <- data.frame(config = paste0("B2_MCC_", tag), mode = "full",
                    phase = c("chains","pool","probmat","spec","summary","checkrates","wall_total"),
                    seconds = c(t_ch, t_pl, t_pm, t_sp, t_su, t_ra, t_ch+t_pl+t_pm+t_sp+t_su+t_ra),
                    cores = a$cores, head = substr(.head(), 1, 7),
                    when = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  list(snap = snap, tim = tim, adopt = c(pooled = ok_par, probmat = ok_pm, conv = ok_cv))
}
run_mcc <- function(tag) {
  p <- .produce_mcc(tag)
  message("Усыновление 0.7b: pooled=", p$adopt["pooled"],
          " probmat=", p$adopt["probmat"], " conv=", p$adopt["conv"])
  if (!all(p$adopt))
    stop("Перепрогон НЕ совпал с артефактом 0.7b (флаги выше) — слепок не записан, разбираемся.")
  f <- file.path(BD, paste0("B2_MCC_", tag, ".rds"))
  saveRDS(p$snap, f); .append_timings(p$tim, "primary"); s <- p$snap$summary
  message("Слепок: ", f, " (", round(file.size(f)/1e6, 1), " МБ); порог ",
          round(s$threshold["mean"], 2), " HPD [", s$threshold["hpd_lo"], ", ",
          s$threshold["hpd_hi"], "]; Rhat ", paste(round(p$snap$conv$rhat, 3), collapse="/"),
          "; ESS_bulk ", paste(round(p$snap$conv$ess_bulk, 0), collapse= "/ "),
          "; wall ", round(p$tim$seconds[p$tim$phase == "wall_total"], 1), " с")
  invisible(p$snap)
}
verify_mcc <- function(tag) {
  f <- file.path(BD, paste0("B2_MCC_", tag, ".rds"))
  old <- readRDS(f); p <- .produce_mcc(tag)
  ok <- identical(old, p$snap); .append_timings(p$tim, "verify")
  message("identical(old, new) = ", ok, "  [B2_MCC_", tag, ", full]")
  if (!ok) message(paste(all.equal(old, p$snap), collapse = "\n"))
  stopifnot(ok); invisible(ok)
}

