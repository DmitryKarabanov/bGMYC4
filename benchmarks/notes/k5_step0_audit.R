## ══ К5 · Шаг 0 (ред. 2): аудит исходников + счётчики структуры. БЕЗ MCMC и БЕЗ таймингов.
## ══ Ред. 2: инвариант sum(sv)==Nnode сделан УСЛОВНЫМ (только при монотонных высотах);
## ══ на деревьях с отрицательными внутренними рёбрами отклонение СООБЩАЕТСЯ, не ассертится.
## ══ Причина правки: приборный баг ассистента в ред. 1 (безусловный ассерт). См. k5_step0b_diag.R.
## ══ Артефакты: sim/local_k5_A_lik_ps.rds, notes/k5_step0_audit.txt
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO, "benchmarks", "sim")
BN <- file.path(REPO, "benchmarks", "notes")
BM <- file.path(REPO, "benchmarks", "bosmina")
BD <- file.path(REPO, "benchmarks", "baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")

LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); LOG$lines <- c(LOG$lines, s) }
opt_chr <- function(nm) { v <- getOption(nm); if (is.null(v)) "NULL" else format(v) }
blas_chr <- function() { b <- extSoftVersion()[["BLAS"]]; if (!nzchar(b)) "internal Rblas (пусто)" else b }

say("К5 аудит ред.2 | bGMYC4 ", as.character(packageVersion("bGMYC4")),
    " | дефолт ", deparse(formals(bgmyc.singlephy)$likelihood),
    " | R ", as.character(getRversion()), " | BLAS ", blas_chr(), " | ", format(Sys.time()))
gh <- tryCatch(suppressWarnings(system2("git", c("-C", REPO, "rev-parse", "--short", "HEAD"),
                                        stdout = TRUE)), error = function(e) NA_character_)
say("git HEAD: ", if (length(gh) && !is.na(gh[1L])) gh[1L] else "не определён — впиши вручную")
say("опции кэша пакета: fast_cap=", opt_chr("bgmyc.fast_cap"),
    " table_max=", opt_chr("bgmyc.fast_table_max"), " mem_max=", opt_chr("bgmyc.fast_mem_max"))

## ── 1. Паспорт входов ──
need <- c(file.path(SD, "2.4.e1.R"), file.path(SD, "fixture_lib.R"),
          file.path(SD, "m21e", "chains_S40_r2.rds"))
miss <- need[!file.exists(need)]
if (length(miss)) { for (m in miss) say("НЕТ ФАЙЛА: ", m); stop("Нет обязательных входов") }
for (p in need) say("md5 ", basename(p), "  ", unname(tools::md5sum(p)))
optf <- c(file.path(BM, "mcc_collapsed.rds"), file.path(BM, "mcc_full.rds"),
          file.path(BD, "B1_east10.rds"), file.path(BD, "B2_MCC_220.rds"),
          file.path(BD, "B2_MCC_601.rds"),
          file.path(SD, "local_s24e_chains_S40_r2_k0_200k.rds"))
for (p in optf) say(if (file.exists(p)) paste0("md5 ", basename(p), "  ", unname(tools::md5sum(p)))
                    else paste0("НЕТ (необязательный): ", basename(p)))

## ── 2. Оракул: только определения, без побочных эффектов ──
exprs <- parse(file = file.path(SD, "2.4.e1.R"))
want <- c("rates_ps", "lik_ps"); found <- character(0)
E <- new.env(parent = baseenv())
for (e in exprs) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
      as.character(e[[2L]]) %in% want) { eval(e, envir = E); found <- c(found, as.character(e[[2L]])) }
}
stopifnot(length(found) == 2L, setequal(found, want),
          is.function(E$rates_ps), is.function(E$lik_ps),
          identical(names(formals(E$rates_ps)), c("params", "data", "kappa")),
          identical(names(formals(E$lik_ps)),   c("params", "data", "kappa")),
          identical(parent.env(E), baseenv()))
say("оракул извлечён: ", paste(found, collapse = ", "),
    " | строк deparse: rates_ps=", length(deparse(E$rates_ps)),
    ", lik_ps=", length(deparse(E$lik_ps)))
fA <- file.path(SD, "local_k5_A_lik_ps.rds")
saveRDS(E, fA); E2 <- readRDS(fA)
stopifnot(identical(parent.env(E2), baseenv()),
          identical(environment(E2$lik_ps), E2), identical(environment(E2$rates_ps), E2))
say("A заморожен и перечитан: ", fA, " (родитель baseenv, обе функции внутри)")

## ── 3. Смоук + справка κ=∞ против bgmyc.lik (НЕ гейт: guard-семантика разная) ──
data(east10, package = "bGMYC4", envir = environment())
tr_e <- east10[[1]]; dat_e <- bgmyc.dataprep(tr_e); NN_e <- tr_e$Nnode
t_sm <- max(2L, as.integer(round(NN_e * 0.35)))
v0 <- E2$lik_ps(c(1, 1, t_sm), dat_e, 0); vI <- E2$lik_ps(c(1, 1, t_sm), dat_e, Inf)
stopifnot(is.finite(v0), is.finite(vI))
say("смоук E2 east10[[1]]: t=", t_sm, " logL(k=0)=", sprintf("%.6f", v0),
    " logL(k=Inf)=", sprintf("%.6f", vI))
gr <- expand.grid(py = c(0.3, 1, 1.7), pc = c(0.2, 1, 1.9),
                  t = unique(pmax(2L, as.integer(round(NN_e * c(0.10, 0.35, 0.65, 0.90))))))
dI <- rep(NA_real_, nrow(gr)); fin <- logical(nrow(gr))
for (i in seq_len(nrow(gr))) {
  p <- c(gr$py[i], gr$pc[i], gr$t[i])
  a <- E2$lik_ps(p, dat_e, Inf); b <- bgmyc.lik(p, dat_e)
  fin[i] <- identical(is.finite(a), is.finite(b))
  if (is.finite(a) && is.finite(b)) dI[i] <- abs(a - b)
}
say("справка k=Inf vs bgmyc.lik (", nrow(gr), " случаев): max|d|=",
    if (any(is.finite(dI))) sprintf("%.3e", max(dI, na.rm = TRUE)) else "все -Inf",
    " | совпадение конечности: ", all(fin))

## ── 4. Фикстуры и замороженные par ──
FX <- new.env(parent = globalenv()); source(file.path(SD, "fixture_lib.R"), local = FX)
tr_s <- FX$get_tree(FX$unwrap_chains(readRDS(file.path(SD, "m21e", "chains_S40_r2.rds"))))
fx <- list(F1_S40_r2 = tr_s, F2_east10_1 = tr_e)
if (file.exists(file.path(BM, "mcc_collapsed.rds"))) fx$F3_MCC_220 <- readRDS(file.path(BM, "mcc_collapsed.rds"))
if (file.exists(file.path(BM, "mcc_full.rds")))      fx$F4_MCC_601 <- readRDS(file.path(BM, "mcc_full.rds"))
par_src <- list(F1_S40_r2   = file.path(SD, "m21e", "chains_S40_r2.rds"),
                F2_east10_1 = file.path(BD, "B1_east10.rds"),
                F3_MCC_220  = file.path(BD, "B2_MCC_220.rds"),
                F4_MCC_601  = file.path(BD, "B2_MCC_601.rds"))
get_par <- function(nm) {
  p <- par_src[[nm]]; if (is.null(p) || !file.exists(p)) return(NULL)
  o <- readRDS(p)
  if (is.matrix(o)) return(o)
  if (is.list(o) && "par" %in% names(o)) {
    q <- o[["par"]]
    if (is.matrix(q)) return(q)
    if (is.list(q) && length(q) && is.matrix(q[[1L]])) return(q[[1L]])  # B1: дерево №1
    return(NULL)
  }
  ch <- tryCatch(FX$unwrap_chains(o), error = function(e) NULL)
  if (!is.null(ch)) return(do.call(rbind, lapply(ch, function(r) r[["par"]])))
  NULL
}

## ── 5. Счётчики структуры + независимая проверка «сегменты→матрица» ──
counters <- function(tr) {
  dat <- bgmyc.dataprep(tr)
  NN <- length(dat[["internod"]])
  stopifnot(length(dat[["n"]]) == NN, NN == tr$Nnode)
  nvec <- integer(NN); segs <- integer(NN); alph <- integer(NN)
  pold <- numeric(NN); pnew <- numeric(NN); byt <- numeric(NN)
  dev <- numeric(NN); exc <- integer(NN); mis <- integer(NN)
  recon <- TRUE
  for (ti in 2:NN) {
    n <- dat[["n"]][[ti]]; mat <- dat[["list.i.mat"]][[ti]]; sv <- dat[["list.s.nod"]][[ti]]
    stopifnot(is.null(dimnames(mat)))
    blk <- mat[seq_len(n), , drop = FALSE]
    vc <- sort(unique(as.vector(blk))); L <- length(vc)
    vy <- sort(unique(mat[n + 1L, ])); Lv <- length(vy)
    R <- matrix(0, nrow = n, ncol = NN); S <- 0L
    if (n > 0L) for (j in seq_len(n)) {
      row <- blk[j, ]
      d <- which(diff(row) != 0)
      st <- c(1L, d + 1L); en <- c(d, NN)
      vals <- row[st]; keep <- vals != 0
      S <- S + sum(keep)
      for (k in which(keep)) R[j, st[k]:en[k]] <- vals[k]
    }
    recon <- recon && identical(R, blk)
    cs <- colSums(sv)
    dev[ti] <- sum(cs) - NN; exc[ti] <- sum(pmax(cs - 1, 0)); mis[ti] <- sum(cs == 0)
    nvec[ti] <- n; segs[ti] <- S; alph[ti] <- L
    pold[ti] <- (n + 1) * NN; pnew[ti] <- L + Lv
    byt[ti] <- 24 * S + 8 * L + 16 * Lv + 4 * NN + 8 * n   # оценка, без заголовков объектов
  }
  stopifnot(all(dev == exc - mis))                          # бухгалтерия счёта узлов
  list(NN = NN, nvec = nvec, segs = segs, alph = alph, pold = pold, pnew = pnew,
       byt = byt, recon = recon, dev = dev, exc = exc, mis = mis)
}
traffic_line <- function(cc, p, label) {
  NN <- cc$NN; w <- tabulate(as.integer(p[, 3]), nbins = NN)
  stopifnot(sum(w) == nrow(p))
  say("   ", label, ": выборок ", nrow(p), " | уник.порогов ", sum(w > 0),
      " | взвеш. степеней old ", sprintf("%.0f", sum(w * cc$pold) / sum(w)),
      " | new ", sprintf("%.1f", sum(w * cc$pnew) / sum(w)),
      " | new/old ", sprintf("%.4f", sum(w * cc$pnew) / sum(w * cc$pold)),
      " | доля визитов при n<=2 ",
      sprintf("%.3f", sum(w[cc$nvec <= 2 & seq_len(NN) >= 2]) / sum(w)))
}
say("── счётчики структуры (времени не мерим) ──")
for (nm in names(fx)) {
  tr <- fx[[nm]]; Ntip <- length(tr$tip.label); cc <- counters(tr); NN <- cc$NN
  il <- tr$edge.length[tr$edge[, 2] > Ntip]
  mono <- all(il >= 0)
  stopifnot(cc$recon, max(cc$segs) <= Ntip)
  if (mono) stopifnot(all(cc$dev == 0))                     # УСЛОВНЫЙ инвариант
  aff <- which(cc$dev != 0)
  say(nm, ": Ntip ", Ntip, " | Nnode ", NN,
      " | отпечаток sum(edge.length) ", sprintf("%.17g", sum(tr$edge.length)),
      " | n на порогах ", min(cc$nvec[2:NN]), "..", max(cc$nvec[2:NN]),
      " | max сегментов ", max(cc$segs), " | max L ", max(cc$alph),
      " | max таблица ", sprintf("%.2f", max(cc$byt) / 1024^2), " МиБ",
      " | медиана new/old по порогам ", sprintf("%.4f", median(cc$pnew[2:NN] / cc$pold[2:NN])))
  say("   внутр. рёбра: отр. ", sum(il < 0), " (min ", sprintf("%.6f", min(il)), ")",
      " | монотонные высоты: ", mono,
      " | порогов с sum(sv)!=Nnode: ", length(aff),
      if (length(aff)) paste0(" (t ", min(aff), "..", max(aff), ", dev ",
                              sprintf("%+g", min(cc$dev[aff])), "..", sprintf("%+g", max(cc$dev[aff])), ")") else "",
      " | max двойной счёт ", max(cc$exc), " | max пропуски ", max(cc$mis))
  p <- get_par(nm)
  if (!is.null(p)) traffic_line(cc, p, "трафик (паспорт)") else say("   трафик: par нет — пропускаю")
  if (nm == "F1_S40_r2" && file.exists(file.path(SD, "local_s24e_chains_S40_r2_k0_200k.rds"))) {
    ch0 <- FX$unwrap_chains(readRDS(file.path(SD, "local_s24e_chains_S40_r2_k0_200k.rds")))
    traffic_line(cc, do.call(rbind, lapply(ch0, function(r) r[["par"]])), "трафик (k=0 @200k)")
  }
  say("   сегменты->матрица identical на всех порогах: ", cc$recon)
  rm(cc); invisible(gc())
}
say("Итог: аудит пройден. MCMC и таймингов не было. Шаг 2 (ps_lib.R) — после подтверждения автора.")
writeLines(LOG$lines, file.path(BN, "k5_step0_audit.txt"), useBytes = TRUE)