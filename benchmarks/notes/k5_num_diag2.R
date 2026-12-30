## ══ К5 · Локализация ОСТАТОЧНОГО канала после ред.3. Без MCMC, без таймингов.
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); BN <- file.path(REPO,"benchmarks","notes")
BM <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
source(file.path(SD,"ps_lib.R"))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); LOG$lines <- c(LOG$lines,s) }
A <- readRDS(file.path(SD,"local_k5_A_lik_ps.rds"))
FX <- new.env(parent = globalenv()); source(file.path(SD,"fixture_lib.R"), local = FX)
data(east10, package = "bGMYC4", envir = environment())
fx <- list(F1_S40_r2 = FX$get_tree(FX$unwrap_chains(readRDS(file.path(SD,"m21e","chains_S40_r2.rds")))),
           F2_east10_1 = east10[[1]])
if (file.exists(file.path(BM,"mcc_collapsed.rds"))) fx$F3_MCC_220 <- readRDS(file.path(BM,"mcc_collapsed.rds"))
if (file.exists(file.path(BM,"mcc_full.rds")))      fx$F4_MCC_601 <- readRDS(file.path(BM,"mcc_full.rds"))
PY <- c(0.001,0.3,1.0,1.499); PC <- c(0.001,0.2,1.0,1.999); KK <- c(0,1,Inf)
rel <- function(a,b) { s <- pmax(abs(a),abs(b)); r <- abs(a-b)/s; r[s==0] <- 0; max(r) }
best <- list(rb = -1, si = -1, rb_case = NULL, si_case = NULL)
for (nm in names(fx)) {
  tr <- fx[[nm]]; dat <- bgmyc.dataprep(tr); NN <- tr$Nnode
  cache <- new.env(parent = emptyenv())
  ts <- unique(pmax(2L, as.integer(round(NN * c(0,0.10,0.35,0.65,0.90,1.0)))))
  gr <- expand.grid(py = PY, pc = PC, t = ts, k = KK)
  for (i in seq_len(nrow(gr))) {
    p <- c(gr$py[i], gr$pc[i], gr$t[i]); k <- gr$k[i]
    ro <- A$rates_ps(p, dat, k); rf <- ps_rates(p, dat, k, cache = cache)
    if (!is.null(ro) && !is.null(rf)) {
      r <- rel(ro$b, rf$b); s <- abs(sum(ro$b*ro$x) - sum(rf$b*rf$x))
      if (r > best$rb) { best$rb <- r; best$rb_case <- list(nm=nm,p=p,k=k,ti=gr$t[i]) }
      if (s > best$si) { best$si <- s; best$si_case <- list(nm=nm,p=p,k=k,ti=gr$t[i]) }
    }
  }
  rm(dat, cache); invisible(gc())
}
decomp <- function(cs, label) {
  tr <- fx[[cs$nm]]; dat <- bgmyc.dataprep(tr)
  cache <- new.env(parent = emptyenv()); tb <- .ps_tab(dat, cs$ti, cache)
  p <- cs$p; k <- cs$k; n <- tb$n; mat <- dat$list.i.mat[[ti <- cs$ti]]; x <- dat$internod
  rf <- ps_rates(p, dat, k, cache = cache); ro <- A$rates_ps(p, dat, k)
  pp <- c(rep(p[2], n), p[1]); mp <- mat^pp; mp[mat == 0] <- 0
  Dc_o <- as.numeric(mp[seq_len(n), , drop = FALSE] %*% x)
  Dy_o <- sum(mp[n + 1L, ] * x)
  l0_o <- sum(tb$Ec) / sum(Dc_o)
  lc_o <- if (!is.finite(k)) rep(l0_o, n) else (k + tb$Ec) / (k / l0_o + Dc_o)
  Dc_dir <- vapply(seq_len(n), function(j) sum(rf$w[tb$sp == j]), numeric(1))
  asm_fast <- function(lc, Dy) {
    w2 <- lc[tb$sp] * rf$pvc[tb$vidx]; v <- tb$dsign * w2[tb$dsrc]
    c(0, cumsum(v)[tb$dlast])[tb$dmap] + (tb$Ey/Dy) * rf$pvy[tb$iy]
  }
  asm_dense <- function(lc, Dy) as.numeric(t(mp) %*% c(lc, tb$Ey/Dy))
  b_oo <- asm_dense(lc_o, Dy_o); b_fo <- asm_dense(rf$lc, rf$Dy)
  b_of <- asm_fast(lc_o, Dy_o); b_ff <- asm_fast(rf$lc, rf$Dy)
  say(label, ": ", cs$nm, " py=", p[1], " pc=", p[2], " t=", cs$ti, " kappa=", k, " n=", n)
  say("   самопроверка разложения: b_oo==оракул ", rel(b_oo, ro$b),
      " | b_ff==fast ", rel(b_ff, rf$b), " (оба ожидаем 0)")
  say("   rel Dc: разность cumsum ", sprintf("%.3e", rel(rf$Dc, Dc_o)),
      " | прямая сумма по видам ", sprintf("%.3e", rel(Dc_dir, Dc_o)),
      " | Dy ", sprintf("%.3e", rel(rf$Dy, Dy_o)),
      " | lc ", sprintf("%.3e", rel(rf$lc, lc_o)))
  say("   вклад в b: только lc ", sprintf("%.3e", rel(b_fo, b_oo)),
      " | только сборка (разностный массив) ", sprintf("%.3e", rel(b_of, b_oo)),
      " | итого ", sprintf("%.3e", rel(rf$b, ro$b)))
  say("   динамика: max cumsum(w) ", sprintf("%.6g", max(cumsum(rf$w))),
      " | min Dc ", sprintf("%.6g", min(Dc_o)), " | max Dc ", sprintf("%.6g", max(Dc_o)),
      " | отношение ", sprintf("%.3g", max(Dc_o)/min(Dc_o)))
}
decomp(best$rb_case, "АРГМАКС rel|db|")
decomp(best$si_case, "АРГМАКС |d sum(b*x)|")
writeLines(LOG$lines, file.path(BN, "k5_num_diag2.txt"), useBytes = TRUE)