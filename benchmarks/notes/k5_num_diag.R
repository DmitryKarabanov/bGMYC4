## ══ К5 · Локализация максимума расхождения (тревога >1e-10 сработала на сетке).
## ══ Без MCMC, без таймингов. Артефакт: notes/k5_num_diag.txt
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); BN <- file.path(REPO,"benchmarks","notes")
BM <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
source(file.path(SD,"ps_lib.R"))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); LOG$lines <- c(LOG$lines, s) }
A <- readRDS(file.path(SD,"local_k5_A_lik_ps.rds"))
FX <- new.env(parent = globalenv()); source(file.path(SD,"fixture_lib.R"), local = FX)
data(east10, package = "bGMYC4", envir = environment())
fx <- list(F1_S40_r2 = FX$get_tree(FX$unwrap_chains(readRDS(file.path(SD,"m21e","chains_S40_r2.rds")))),
           F2_east10_1 = east10[[1]])
if (file.exists(file.path(BM,"mcc_collapsed.rds"))) fx$F3_MCC_220 <- readRDS(file.path(BM,"mcc_collapsed.rds"))
if (file.exists(file.path(BM,"mcc_full.rds")))      fx$F4_MCC_601 <- readRDS(file.path(BM,"mcc_full.rds"))
PY <- c(0.001,0.3,1.0,1.499); PC <- c(0.001,0.2,1.0,1.999); KK <- c(0,1,Inf)
ulps <- function(a,b) { s <- max(abs(a),abs(b)); if (s == 0) 0 else
  abs(a-b)/(.Machine$double.eps * 2^floor(log2(s))) }
best <- list(dl = -1, rb = -1, dl_case = NULL, rb_case = NULL)
for (nm in names(fx)) {
  tr <- fx[[nm]]; dat <- bgmyc.dataprep(tr); NN <- tr$Nnode
  cache <- new.env(parent = emptyenv())
  ts <- unique(pmax(2L, as.integer(round(NN * c(0,0.10,0.35,0.65,0.90,1.0)))))
  gr <- expand.grid(py = PY, pc = PC, t = ts, k = KK)
  for (i in seq_len(nrow(gr))) {
    p <- c(gr$py[i], gr$pc[i], gr$t[i]); k <- gr$k[i]
    o <- A$lik_ps(p, dat, k); f <- lik_ps_fast(p, dat, k, cache = cache, oracle = A$lik_ps)
    if (is.finite(o) && is.finite(f) && abs(o-f) > best$dl) {
      best$dl <- abs(o-f); best$dl_case <- list(nm=nm, p=p, k=k, ti=gr$t[i], o=o, f=f)
    }
    ro <- A$rates_ps(p, dat, k); rf <- ps_rates(p, dat, k, cache = cache)
    if (!is.null(ro) && !is.null(rf)) {
      s <- pmax(abs(ro$b), abs(rf$b)); r <- abs(ro$b - rf$b)/s; r[s == 0] <- 0
      if (max(r) > best$rb) { best$rb <- max(r); best$rb_case <- list(nm=nm, p=p, k=k, ti=gr$t[i]) }
    }
  }
  rm(dat, cache); invisible(gc())
}
report_case <- function(cs, label) {
  tr <- fx[[cs$nm]]; dat <- bgmyc.dataprep(tr)
  cache <- new.env(parent = emptyenv()); tb <- .ps_tab(dat, cs$ti, cache)
  x <- dat$internod
  direct <- vapply(seq_along(tb$start), function(k) sum(x[tb$start[k]:tb$end[k]]), numeric(1))
  rwx <- abs(tb$wx_seg - direct)/pmax(abs(direct), 1e-300)
  dy <- as.numeric(vapply(split(x, factor(tb$iy, levels = seq_along(tb$vy))), sum, numeric(1)))
  rwy <- abs(tb$wx_y - dy)/pmax(abs(dy), 1e-300)
  say(label, ": ", cs$nm, " py=", cs$p[1], " pc=", cs$p[2], " t=", cs$ti, " kappa=", cs$k)
  if (!is.null(cs$o))
    say("   logL оракул ", sprintf("%.10g", cs$o), " | fast ", sprintf("%.10g", cs$f),
        " |абс| ", sprintf("%.3e", abs(cs$o - cs$f)),
        " |отн| ", sprintf("%.3e", abs(cs$o - cs$f)/max(abs(cs$o), abs(cs$f))),
        " |ULP≈ ", sprintf("%.1f", ulps(cs$o, cs$f)))
  say("   n=", tb$n, " | сегментов ", length(tb$start),
      " | max cumsum(x) ", sprintf("%.6g", max(cumsum(x))),
      " | min wx_seg ", sprintf("%.6g", min(tb$wx_seg)),
      " | max rel|wx_seg − прямая сумма| ", sprintf("%.3e", max(rwx)),
      " | max rel|wx_y − прямая сумма| ", sprintf("%.3e", max(rwy)))
}
report_case(best$dl_case, "АРГМАКС |dlogL|")
report_case(best$rb_case, "АРГМАКС rel|db|")
writeLines(LOG$lines, file.path(BN, "k5_num_diag.txt"), useBytes = TRUE)