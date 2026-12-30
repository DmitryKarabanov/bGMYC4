## ══ К3 · Шаг 0+1a: заморозка A (checkrates ДО правки), реконструкция фикстур,
## ══ гейт A == слепки rates, инвентарь, стоимость «до». MCMC не гоняем.
## ══ Артефакты: bosmina/local_k3_A_checkrates.rds, bosmina/local_k3_fixtures.rds,
## ══           notes/k3_step0_audit.txt
REPO <- "C:/GEN/bGMYC4"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
BN <- file.path(REPO, "benchmarks", "notes")
BM <- file.path(REPO, "benchmarks", "bosmina")
BD <- file.path(REPO, "benchmarks", "baseline")

LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); LOG$lines <- c(LOG$lines, s) }
say("К3 аудит | bGMYC4 ", as.character(packageVersion("bGMYC4")),
    " | дефолт ", deparse(formals(bgmyc.singlephy)$likelihood),
    " | BLAS ", extSoftVersion()[["BLAS"]], " | ", format(Sys.time()))

## ── 0. Входные файлы: существование + md5 (паспорт), до любых вычислений ──
need <- c(file.path(BD, "B1_east10.rds"), file.path(BD, "B2_100_hap.rds"),
          file.path(BD, "B2_MCC_220.rds"), file.path(BD, "B2_MCC_601.rds"),
          file.path(BM, "trees_collapsed_800.rds"),
          file.path(BM, "mcc_collapsed.rds"), file.path(BM, "mcc_full.rds"))
miss <- need[!file.exists(need)]
if (length(miss)) { for (m in miss) say("НЕТ ФАЙЛА: ", m); stop("Нет входов — аудит не начинаем") }
for (p in need) say("md5 ", basename(p), "  ", unname(tools::md5sum(p)))

## ── 1. Заморозка A: САМОДОСТАТОЧНЫЙ частный env (урок K1b) ──
## Зачем: namespace-родитель сериализуется по имени и после переустановки
## подменит зависимости. Копируем checkrates И dataprep внутрь E, родитель baseenv().
ns <- asNamespace("bGMYC4")
E <- new.env(parent = baseenv())
E$bgmyc.dataprep <- get("bgmyc.dataprep", envir = ns); environment(E$bgmyc.dataprep) <- E
E$checkrates     <- get("checkrates",     envir = ns); environment(E$checkrates)     <- E
stopifnot(identical(deparse(body(E$checkrates)), deparse(body(get("checkrates", envir = ns)))))
fA <- file.path(BM, "local_k3_A_checkrates.rds")
saveRDS(E, fA)
E2 <- readRDS(fA)   # дальше работаем ТОЛЬКО с E2 — проверяем сам артефакт
stopifnot(identical(parent.env(E2), baseenv()),
          exists("checkrates", envir = E2, inherits = FALSE),
          exists("bgmyc.dataprep", envir = E2, inherits = FALSE),
          identical(environment(E2$checkrates), E2),
          identical(environment(E2$bgmyc.dataprep), E2))
say("A заморожен и перечитан: ", fA, " (родитель baseenv, dataprep внутри)")

## ── 2. Реконструкция: деревья + ЗАМОРОЖЕННЫЕ par (без MCMC) ──
data(east10, package = "bGMYC4", envir = environment())
IDX100 <- as.integer(round(seq(1, 800, length.out = 100)))
hap  <- readRDS(file.path(BM, "trees_collapsed_800.rds"))[IDX100]
trM2 <- readRDS(file.path(BM, "mcc_collapsed.rds"))
trM6 <- readRDS(file.path(BM, "mcc_full.rds"))
mk1 <- function(tr, m) { o <- list(tree = tr, par = m); class(o) <- "singlebgmyc"; o }
mkm <- function(trs, ps) { o <- mapply(mk1, trs, ps, SIMPLIFY = FALSE); class(o) <- "multibgmyc"; o }
pB1 <- readRDS(file.path(BD, "B1_east10.rds"))[["par"]]
pB2 <- readRDS(file.path(BD, "B2_100_hap.rds"))[["par"]]
pM2 <- readRDS(file.path(BD, "B2_MCC_220.rds"))[["par"]]
pM6 <- readRDS(file.path(BD, "B2_MCC_601.rds"))[["par"]]
stopifnot(is.matrix(pM2), is.matrix(pM6), length(pB1) == 10L, length(pB2) == 100L)
fx <- list(
  B1_east10  = list(obj = mkm(east10, pB1), trs = east10),
  B2_100_hap = list(obj = mkm(hap, pB2),    trs = hap),
  B2_MCC_220 = list(obj = mk1(trM2, pM2),   trs = list(trM2)),
  B2_MCC_601 = list(obj = mk1(trM6, pM6),   trs = list(trM6)))
saveRDS(fx, file.path(BM, "local_k3_fixtures.rds"))
say("фикстуры сохранены: benchmarks/bosmina/local_k3_fixtures.rds")

## ── 3. Заморозка == установленный checkrates (B1): исправность E2 до слепков ──
rE2  <- suppressMessages(E2$checkrates(fx$B1_east10$obj))
rIns <- suppressMessages(checkrates(fx$B1_east10$obj))
say("E2 == установленный (B1): ", identical(rE2, rIns))
stopifnot(identical(rE2, rIns))

## ── 4. timings.csv — справка 0.2, НЕ гейт, защищённое чтение ──
tf <- file.path(BD, "timings.csv")
if (file.exists(tf)) {
  tim <- read.csv(tf, stringsAsFactors = FALSE)
  if (all(c("phase", "config", "mode", "seconds") %in% names(tim))) {
    ct <- tim[tim$phase == "checkrates", , drop = FALSE]
    say("timings.csv, фаза checkrates:")
    say(paste(capture.output(print(ct, row.names = FALSE)), collapse = "\n"))
  } else say("timings.csv: иные колонки (", paste(names(tim), collapse = ", "), ") — пропускаю")
} else say("timings.csv нет — пропускаю (справка, не гейт)")

## ── 5. Инвентарь + ГЕЙТ A == слепок rates + стоимость «до» ──
gateA <- logical(0)
for (nm in names(fx)) {
  o <- fx[[nm]]$obj; trs <- fx[[nm]]$trs
  snap <- readRDS(file.path(BD, paste0(nm, ".rds")))
  ps <- if (inherits(o, "multibgmyc")) lapply(o, function(r) r[["par"]]) else list(o[["par"]])
  M <- do.call(rbind, ps)
  if (nrow(snap[["rates"]]) != nrow(M))
    stop(nm, ": строк rates в слепке ", nrow(snap[["rates"]]), " != выборок ", nrow(M))
  dats <- lapply(trs, bgmyc.dataprep)   # только для инвентаря n
  minn <- min(vapply(seq_along(ps), function(i) {
    ut <- sort(unique(as.integer(ps[[i]][, 3])))
    min(vapply(ut, function(t) as.numeric(dats[[i]][["n"]][[t]]), numeric(1)))
  }, numeric(1)))
  el <- system.time(rA <- suppressMessages(E2$checkrates(o)))[["elapsed"]]
  ok <- identical(rA, snap[["rates"]]); gateA <- c(gateA, ok)
  say(nm, ": выборок ", nrow(M), " | уник.порогов ", length(unique(M[, 3])),
      " | min py ", sprintf("%.4g", min(M[, 1])), " | min pc ", sprintf("%.4g", min(M[, 2])),
      " | min n ", minn, " | checkrates «до» ", round(el, 2), " с | A==слепок: ", ok)
}
say("ГЕЙТ A==слепок rates (все фикстуры): ", all(gateA))
if (!all(gateA)) stop("A не воспроизвёл замороженные rates — СТОП, разбираемся до правок")
say("Готово. Лог: benchmarks/notes/k3_step0_audit.txt")
writeLines(LOG$lines, file.path(BN, "k3_step0_audit.txt"), useBytes = TRUE)