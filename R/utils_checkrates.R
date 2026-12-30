## Internal helpers for checkrates() (K3). Not exported.
##
## For a fixed threshold the profile-likelihood denominator
##   D(p) = sum_{i,j} M[i,j]^p * x[j]
## collapses over the ALPHABET of M values: w[v] = sum_{(i,j): M[i,j]=v} x[j],
##   D(p) = sum_v w[v] * v^p.
## M has few distinct values (<= n+1) while exponents p are as numerous as
## samples, so the collapse is where the speed-up comes from (K3: 3-5x versus
## powering the full block). Guard 0^0: empty intervals contribute zero at any p.

.cr_wcounts <- function(B, x) {
  rs <- rowsum(rep(x, each = nrow(B)), as.vector(B), reorder = TRUE)
  list(v = as.numeric(rownames(rs)), w = as.numeric(rs))
}

.cr_denoms <- function(v, w, exps) {
  P <- outer(v, exps, "^")
  P[v == 0, ] <- 0
  as.numeric(crossprod(w, P))
}

## Direct guarded path: alphabet fallback, and the oracle used by the tests.
.cr_direct <- function(py, pc, t, dat) {
  if (is.na(t) || t < 2 || t > length(dat[["n"]])) return(c(NA_real_, NA_real_))
  n <- dat[["n"]][[t]]
  S <- dat[["list.s.nod"]][[t]]; M <- dat[["list.i.mat"]][[t]]; x <- dat[["internod"]]
  Md <- M[n + 1, ]; Mp <- Md^py; Mp[Md == 0] <- 0
  lam_div <- sum(S[n + 1, ]) / sum(Mp * x)
  if (n == 0) return(c(lam_div, NA_real_))
  Mc <- M[seq_len(n), , drop = FALSE]; Mcp <- Mc^pc; Mcp[Mc == 0] <- 0
  c(lam_div, sum(S[seq_len(n), , drop = FALSE]) / sum(Mcp %*% x))
}

## Group samples by threshold; return an m x 2 matrix (lambda.div, lambda.coal).
## cap is the single alphabet rule: beyond it (or for non-integer / negative
## values) fall back to the direct path. Never triggered on the K3 fixtures.
.cr_tree <- function(P, dat, cap = 1024L) {
  m <- nrow(P); out <- matrix(NA_real_, m, 2L); tt <- as.integer(P[, 3])
  for (g in split(seq_len(m), tt)) {
    t <- tt[g[1]]
    if (is.na(t) || t < 2 || t > length(dat[["n"]])) next
    n <- dat[["n"]][[t]]
    S <- dat[["list.s.nod"]][[t]]; M <- dat[["list.i.mat"]][[t]]; x <- dat[["internod"]]
    Md <- M[n + 1, ]; ev_div <- sum(S[n + 1, ]); upy <- sort(unique(P[g, 1]))
    vd <- sort(unique(Md))
    okd <- length(vd) <= cap && all(vd >= 0) && all(vd == round(vd))
    if (n >= 1) {
      Mc <- M[seq_len(n), , drop = FALSE]
      ev_coal <- sum(S[seq_len(n), , drop = FALSE])
      upc <- sort(unique(P[g, 2])); vc <- sort(unique(as.vector(Mc)))
      okc <- length(vc) <= cap && all(vc >= 0) && all(vc == round(vc))
    } else okc <- TRUE
    if (!okd || !okc) {
      for (j in g) out[j, ] <- .cr_direct(P[j, 1], P[j, 2], t, dat)
      next
    }
    wd <- .cr_wcounts(matrix(Md, nrow = 1L), x); Dd <- .cr_denoms(wd$v, wd$w, upy)
    if (n >= 1) { wc <- .cr_wcounts(Mc, x); Dc <- .cr_denoms(wc$v, wc$w, upc) }
    out[g, 1] <- ev_div / Dd[match(P[g, 1], upy)]
    if (n >= 1) out[g, 2] <- ev_coal / Dc[match(P[g, 2], upc)]
  }
  out
}
