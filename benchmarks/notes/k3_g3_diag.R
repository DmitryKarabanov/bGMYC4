## К3 · диагностика G3: полная точность + независимый оракул + скан pc
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina")
sys.source(file.path(BN, "checkrates_proto.R"), envir = environment())
E2 <- readRDS(file.path(BM, "local_k3_A_checkrates.rds"))
data(east10, package = "bGMYC4", envir = environment())
tr <- east10[[1]]; d <- bgmyc.dataprep(tr)
tp <- which(vapply(d[["n"]], function(z) is.numeric(z) && length(z) == 1 && z >= 1, logical(1)))[1]
n <- d[["n"]][[tp]]; S <- d[["list.s.nod"]][[tp]]; M <- d[["list.i.mat"]][[tp]]; x <- d[["internod"]]
Mc <- M[seq_len(n), , drop = FALSE]; ev <- sum(S[seq_len(n), , drop = FALSE])
## независимый оракул при pc=0: знаменатель = сумма x[j] по ненулевым (i,j), третий порядок
den_true <- sum(rep(x, each = n)[as.vector(Mc) != 0]); lam_true <- ev / den_true
o0 <- list(tree = tr, par = matrix(c(1, 0, tp, NA_real_), nrow = 1)); class(o0) <- "singlebgmyc"
r_old <- suppressMessages(E2$checkrates(o0))[, 5]
r_wx <- checkrates_proto(o0, "wx")[, 5]; r_cs <- checkrates_proto(o0, "cs")[, 5]
r_g <- .direct_guarded(1, 0, tp, d)[2]
cat("t =", tp, "| n =", n, "| ev_coal =", ev, "| denom_oracle =", format(den_true, digits = 17), "\n")
cat(sprintf("old     %.17g\nwx      %.17g\ncs      %.17g\nguarded %.17g\noracle  %.17g\n",
            r_old, r_wx, r_cs, r_g, lam_true))
rel <- function(a, b) abs(a - b) / pmax(abs(a), abs(b))
cat(sprintf("rel wx-guarded   %.3e\nrel cs-guarded   %.3e\nrel wx-cs        %.3e\nrel wx-oracle    %.3e\nrel cs-oracle    %.3e\nrel guard-oracle %.3e\n",
            rel(r_wx, r_g), rel(r_cs, r_g), rel(r_wx, r_cs), rel(r_wx, lam_true), rel(r_cs, lam_true), rel(r_g, lam_true)))
cat("all.equal wx-guarded: "); print(all.equal(r_wx, r_g))
cat("all.equal cs-guarded: "); print(all.equal(r_cs, r_g))
cat("all.equal wx-oracle:  "); print(all.equal(r_wx, lam_true))
cat("\nскан pc (t =", tp, "):\n")
for (pc in c(0, 1e-8, 1e-4, 0.5, 2)) {
  oo <- list(tree = tr, par = matrix(c(1, pc, tp, NA_real_), nrow = 1)); class(oo) <- "singlebgmyc"
  rw <- checkrates_proto(oo, "wx")[, 5]; rc <- checkrates_proto(oo, "cs")[, 5]; rg <- .direct_guarded(1, pc, tp, d)[2]
  cat(sprintf("pc=%-8g wx %.10g | cs %.10g | guard %.10g | rel wx-guard %.2e\n", pc, rw, rc, rg, rel(rw, rg)))
}