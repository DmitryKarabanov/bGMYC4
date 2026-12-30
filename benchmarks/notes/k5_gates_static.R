## ══ К5 · Шаг 3a: статические гейты (объявлены в perf_k5_design.md до прогонов).
## ══ Артефакт: notes/k5_gates_static.txt (строки ^имя (TRUE|FALSE)$ + наблюдаемые max).
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); BN <- file.path(REPO,"benchmarks","notes")
BM <- file.path(REPO,"benchmarks","bosmina"); BD <- file.path(REPO,"benchmarks","baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
source(file.path(SD,"ps_lib.R"))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); LOG$lines <- c(LOG$lines, s) }

fA <- file.path(SD,"local_k5_A_lik_ps.rds")
if (file.exists(fA)) A <- readRDS(fA) else {
  A <- new.env(parent = baseenv()); fnd <- character(0)
  for (e in parse(file = file.path(SD,"2.4.e1.R")))
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% c("rates_ps","lik_ps")) {
      eval(e, envir = A); fnd <- c(fnd, as.character(e[[2L]]))
    }
  stopifnot(length(fnd) == 2L)
}
stopifnot(is.function(A$lik_ps), is.function(A$rates_ps), is.function(ps_rates))
say("К5 гейты 3a | bGMYC4 ", as.character(packageVersion("bGMYC4")), " | ", format(Sys.time()))

FX <- new.env(parent = globalenv()); source(file.path(SD,"fixture_lib.R"), local = FX)
data(east10, package = "bGMYC4", envir = environment())
fx <- list(F1_S40_r2 = FX$get_tree(FX$unwrap_chains(readRDS(file.path(SD,"m21e","chains_S40_r2.rds")))),
           F2_east10_1 = east10[[1]])
if (file.exists(file.path(BM,"mcc_collapsed.rds"))) fx$F3_MCC_220 <- readRDS(file.path(BM,"mcc_collapsed.rds"))
if (file.exists(file.path(BM,"mcc_full.rds")))      fx$F4_MCC_601 <- readRDS(file.path(BM,"mcc_full.rds"))
par_src <- list(F1_S40_r2 = file.path(SD,"m21e","chains_S40_r2.rds"),
                F2_east10_1 = file.path(BD,"B1_east10.rds"),
                F3_MCC_220 = file.path(BD,"B2_MCC_220.rds"),
                F4_MCC_601 = file.path(BD,"B2_MCC_601.rds"))
get_par <- function(nm) {
  p <- par_src[[nm]]; if (is.null(p) || !file.exists(p)) return(NULL)
  o <- readRDS(p)
  if (is.matrix(o)) return(o)
  if (is.list(o) && "par" %in% names(o)) {
    q <- o[["par"]]
    if (is.matrix(q)) return(q)
    if (is.list(q) && length(q) && is.matrix(q[[1L]])) return(q[[1L]])
    return(NULL)
  }
  ch <- tryCatch(FX$unwrap_chains(o), error = function(e) NULL)
  if (!is.null(ch)) return(do.call(rbind, lapply(ch, function(r) r[["par"]])))
  NULL
}
relmax <- function(a, b) { s <- pmax(abs(a), abs(b)); r <- abs(a-b)/s; r[s == 0] <- 0; max(r) }
PY <- c(0.001, 0.3, 1.0, 1.499); PC <- c(0.001, 0.2, 1.0, 1.999); KK <- c(0, 1, Inf)
mx_log <- 0; mx_b <- 0; mx_inv <- 0; mx_rep <- 0
ok_fin <- TRUE; ok_twin <- TRUE; ok_recon <- TRUE; ok_alpha <- TRUE
ok_rep <- TRUE; ok_mono <- TRUE; n_case <- 0L; n_rep <- 0L; n_false <- 0L
fbpkg <- getFromNamespace(".fast_build", "bGMYC4")

for (nm in names(fx)) {
  tr <- fx[[nm]]; dat <- bgmyc.dataprep(tr); NN <- tr$Nnode
  cache <- new.env(parent = emptyenv())
  ts <- unique(pmax(2L, as.integer(round(NN * c(0, 0.10, 0.35, 0.65, 0.90, 1.0)))))
  gr <- expand.grid(py = PY, pc = PC, t = ts, k = KK)
  for (i in seq_len(nrow(gr))) {
    p <- c(gr$py[i], gr$pc[i], gr$t[i]); k <- gr$k[i]
    o <- A$lik_ps(p, dat, k); f <- lik_ps_fast(p, dat, k, cache = cache, oracle = A$lik_ps)
    n_case <- n_case + 1L
    if (!identical(is.finite(o), is.finite(f))) ok_fin <- FALSE
    if (is.finite(o) && is.finite(f)) mx_log <- max(mx_log, abs(o - f))
    ro <- A$rates_ps(p, dat, k); rf <- ps_rates(p, dat, k, cache = cache)
    if (is.null(ro) != is.null(rf)) ok_fin <- FALSE
    if (!is.null(ro) && !is.null(rf)) {
      if (all(is.finite(ro$b)) && all(is.finite(rf$b))) {
        mx_b <- max(mx_b, relmax(ro$b, rf$b))
        mx_inv <- max(mx_inv, abs(sum(rf$b * rf$x) - sum(ro$b * ro$x)))
      } else ok_fin <- FALSE
      if (is.finite(f)) ok_twin <- ok_twin && identical(f, sum(log(rf$b) - rf$b * rf$x))
    }
  }
  for (ti in 2:NN) {
    tb <- .ps_tab(dat, ti, cache); n <- dat$n[[ti]]
    if (isFALSE(tb)) { ok_recon <- FALSE; next }
    ok_recon <- ok_recon &&
      identical(.ps_reconstruct(tb), dat$list.i.mat[[ti]][seq_len(n), , drop = FALSE])
    pk <- fbpkg(dat, ti)
    if (isFALSE(pk)) n_false <- n_false + 1L else
      ok_alpha <- ok_alpha && identical(tb$vc, pk$vc) && identical(tb$vy, pk$vy) &&
      identical(tb$iy, pk$iy) && identical(tb$num_c, pk$num_c) && identical(tb$num_y, pk$num_y)
  }
  il <- tr$edge.length[tr$edge[, 2] > length(tr$tip.label)]
  if (all(il >= 0)) {
    dv <- vapply(2:NN, function(ti) sum(dat$list.s.nod[[ti]]) - NN, numeric(1))
    ok_mono <- ok_mono && all(dv == 0)
  }
  replay <- function(P, k) {
    for (i in seq_len(nrow(P))) {
      pp <- P[i, 1:3]
      o <- A$lik_ps(pp, dat, k); f <- lik_ps_fast(pp, dat, k, cache = cache, oracle = A$lik_ps)
      n_rep <<- n_rep + 1L
      if (!identical(is.finite(o), is.finite(f))) ok_rep <<- FALSE
      if (is.finite(o) && is.finite(f)) mx_rep <<- max(mx_rep, abs(o - f))
    }
  }
  P <- get_par(nm); if (!is.null(P)) replay(P, Inf)
  if (nm == "F1_S40_r2") {
    f0 <- file.path(SD,"local_s24e_chains_S40_r2_k0_200k.rds")
    if (file.exists(f0))
      replay(do.call(rbind, lapply(FX$unwrap_chains(readRDS(f0)), function(r) r[["par"]])), 0)
  }
  say(nm, ": сетка ", nrow(gr), " | пороги 2..", NN, " проверены | .fast_build FALSE ", n_false,
      " (накопл.) | max|dlogL| ", sprintf("%.3e", mx_log), " | max rel|db| ", sprintf("%.3e", mx_b))
  rm(dat, cache); invisible(gc())
}

tr2 <- fx$F2_east10_1; dat2 <- bgmyc.dataprep(tr2)
g2 <- expand.grid(py = PY, pc = PC,
                  t = unique(pmax(2L, as.integer(round(tr2$Nnode * c(0.1, 0.5, 0.9))))), k = KK)
vo <- vapply(seq_len(nrow(g2)), function(i)
  A$lik_ps(c(g2$py[i], g2$pc[i], g2$t[i]), dat2, g2$k[i]), numeric(1))
old <- options(bgmyc.ps_fast = FALSE)
voff <- vapply(seq_len(nrow(g2)), function(i)
  lik_ps_fast(c(g2$py[i], g2$pc[i], g2$t[i]), dat2, g2$k[i], oracle = A$lik_ps), numeric(1))
options(old)
cc2 <- new.env(parent = emptyenv()); old <- options(bgmyc.ps_table_max = 1024)
vcap <- vapply(seq_len(nrow(g2)), function(i)
  lik_ps_fast(c(g2$py[i], g2$pc[i], g2$t[i]), dat2, g2$k[i], cache = cc2, oracle = A$lik_ps), numeric(1))
options(old)
nfb <- .ps_meta(cc2)$fb

gates <- c(G1_logL = mx_log <= 1e-8, G1_finite = ok_fin, G1_brel = mx_b <= 1e-8,
           G1_twin = ok_twin, G2_recon = ok_recon, G3_alphabet = ok_alpha,
           G5_replay_logL = mx_rep <= 1e-8, G5_replay_finite = ok_rep,
           G6_off_identical = identical(vo, voff), G6_cap_identical = identical(vo, vcap),
           G6_fb_counter = nfb > 0, G7_invariant = mx_inv <= 1e-8, G7b_monotone = ok_mono)
say("наблюдаемое: сетка ", n_case, " случаев, replay ", n_rep, " выборок",
    " | max|dlogL| сетка ", sprintf("%.3e", mx_log), " / replay ", sprintf("%.3e", mx_rep),
    " | max rel|db| ", sprintf("%.3e", mx_b), " | max|d sum(b*x)| ", sprintf("%.3e", mx_inv),
    " | .fast_build FALSE ", n_false, " | fallback-счётчик ", nfb)
for (g in names(gates)) say(g, " ", if (gates[[g]]) "TRUE" else "FALSE")
fg <- file.path(BN, "k5_gates_static.txt")
writeLines(LOG$lines, fg, useBytes = TRUE)          # ОДИН раз: say уже наполнил LOG
tx <- readLines(fg)
mm <- regmatches(tx, regexec("^([A-Za-z0-9_]+) (TRUE|FALSE)$", tx))
keep <- lengths(mm) == 3L
got <- vapply(mm[keep], function(z) z[2L], character(1))
val <- vapply(mm[keep], function(z) z[3L], character(1))
if (length(got) != length(gates)) {
  cat("ПАРСЕР: строк ", length(got), " при гейтах ", length(gates), "\n"); print(table(got))
}
stopifnot(length(got) == length(gates), setequal(got, names(gates)),
          all(val[match(names(gates), got)] == ifelse(gates, "TRUE", "FALSE")))
if (!all(gates)) stop("ГЕЙТ НЕ ПРОЙДЕН: ", paste(names(gates)[!gates], collapse = ", "))
say("ВСЕ СТАТИЧЕСКИЕ ГЕЙТЫ ПРОЙДЕНЫ (", length(gates), " шт.)")
writeLines(LOG$lines, fg, useBytes = TRUE)          # финальная строка в лог, без дублей гейтов