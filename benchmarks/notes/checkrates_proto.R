## К3 прототип checkrates (H7). Кандидат для пакета; гейты — k3_step1b_gates.R.
## wx: алфавит + взвешенные счётчики (rowsum) + outer/crossprod.
## cs: полный блок в степени на каждый уникальный экспонент + crossprod с internod.
## Оба: guard 0^0 (пустые интервалы -> 0 при любом p), n=0 -> NA, guard t_idx,
##      fallback по алфавиту (единый кап), class "bgmycrates" + colnames.

.wcounts <- function(B, x) {           # взвешенные счётчики алфавита: w[v]=sum x[j] по (i,j):B[i,j]=v
  rs <- rowsum(rep(x, each = nrow(B)), as.vector(B), reorder = TRUE)
  list(v = as.numeric(rownames(rs)), w = as.numeric(rs))
}
.denoms_wx <- function(v, w, exps) {   # D(p) = sum_v w[v]*v^p ; guard 0^0
  P <- outer(v, exps, "^"); P[v == 0, ] <- 0
  as.numeric(crossprod(w, P))
}
.denoms_cs <- function(B, x, exps) {   # D(p) = sum( (B^p) %*% x ) ; guard 0^0
  vapply(exps, function(p) { Bp <- B^p; Bp[B == 0] <- 0; sum(Bp %*% x) }, numeric(1))
}
.direct_guarded <- function(py, pc, t, dat) {   # fallback + оракул guard-семантики
  if (is.na(t) || t < 2 || t > length(dat[["n"]])) return(c(NA_real_, NA_real_))
  n <- dat[["n"]][[t]]; S <- dat[["list.s.nod"]][[t]]; M <- dat[["list.i.mat"]][[t]]; x <- dat[["internod"]]
  Md <- M[n + 1, ]; Mp <- Md^py; Mp[Md == 0] <- 0
  lam_div <- sum(S[n + 1, ]) / sum(Mp * x)
  if (n == 0) return(c(lam_div, NA_real_))
  Mc <- M[seq_len(n), , drop = FALSE]; Mcp <- Mc^pc; Mcp[Mc == 0] <- 0
  c(lam_div, sum(S[seq_len(n), , drop = FALSE]) / sum(Mcp %*% x))
}
.cr_tree <- function(P, dat, variant, cap) {
  m <- nrow(P); out <- matrix(NA_real_, m, 2); tt <- as.integer(P[, 3])
  for (g in split(seq_len(m), tt)) {
    t <- tt[g[1]]
    if (is.na(t) || t < 2 || t > length(dat[["n"]])) next
    n <- dat[["n"]][[t]]; S <- dat[["list.s.nod"]][[t]]; M <- dat[["list.i.mat"]][[t]]; x <- dat[["internod"]]
    Md <- M[n + 1, ]; ev_div <- sum(S[n + 1, ]); upy <- sort(unique(P[g, 1]))
    vd <- sort(unique(Md))
    okd <- length(vd) <= cap && all(vd >= 0) && all(vd == round(vd))
    if (n >= 1) {
      Mc <- M[seq_len(n), , drop = FALSE]; ev_coal <- sum(S[seq_len(n), , drop = FALSE])
      upc <- sort(unique(P[g, 2])); vc <- sort(unique(as.vector(Mc)))
      okc <- length(vc) <= cap && all(vc >= 0) && all(vc == round(vc))
    } else okc <- TRUE
    if (!okd || !okc) { for (j in g) out[j, ] <- .direct_guarded(P[j, 1], P[j, 2], t, dat); next }
    if (variant == "wx") {
      wd <- .wcounts(matrix(Md, nrow = 1), x); Dd <- .denoms_wx(wd$v, wd$w, upy)
      if (n >= 1) { wc <- .wcounts(Mc, x); Dc <- .denoms_wx(wc$v, wc$w, upc) }
    } else {
      Dd <- .denoms_cs(matrix(Md, nrow = 1), x, upy)
      if (n >= 1) Dc <- .denoms_cs(Mc, x, upc)
    }
    out[g, 1] <- ev_div / Dd[match(P[g, 1], upy)]
    if (n >= 1) out[g, 2] <- ev_coal / Dc[match(P[g, 2], upc)]
  }
  out
}
checkrates_proto <- function(result, variant = c("wx", "cs"), dat = NULL, cap = 1024L) {
  variant <- match.arg(variant)
  if (inherits(result, "multibgmyc")) {
    if (!is.null(dat)) stop("dat= поддерживается только для одиночного дерева; для пула подготовка идёт по дереву.")
    trees <- lapply(result, function(r) r[["tree"]]); pars <- lapply(result, function(r) r[["par"]])
  } else if (inherits(result, "singlebgmyc")) {
    trees <- list(result[["tree"]]); pars <- list(result[["par"]])
    if (!is.null(dat) && !identical(dat[["tree"]], result[["tree"]]))
      stop("dat не соответствует дереву результата (ожидается bgmyc.dataprep(result$tree)).")
  } else stop("result должен быть singlebgmyc или multibgmyc.")
  nrows <- vapply(pars, nrow, integer(1)); total <- sum(nrows)
  BR <- matrix(NA_real_, total, 6); pos <- 0L
  for (i in seq_along(trees)) {
    d <- if (!is.null(dat)) dat else bgmyc.dataprep(trees[[i]])
    P <- pars[[i]]; lam <- .cr_tree(P, d, variant, cap)
    idx <- pos + seq_len(nrows[i])
    BR[idx, 1:3] <- P[, 1:3, drop = FALSE]; BR[idx, 4] <- lam[, 1]; BR[idx, 5] <- lam[, 2]
    pos <- pos + nrows[i]
  }
  BR[, 6] <- BR[, 4] * ((BR[, 3]^BR[, 1]) / BR[, 3])
  colnames(BR) <- c("p.div", "p.coal", "threshold", "lambda.div", "lambda.coal", "lambda.div.mod")
  class(BR) <- "bgmycrates"; BR
}