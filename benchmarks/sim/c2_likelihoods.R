## 2.0c: формы правдоподобия для дизайна C2. ПАКЕТ НЕ МЕНЯЕТСЯ.
.c2_meta <- function(data, t, cache) {
  key <- as.character(t)
  m <- get0(key, envir = cache, inherits = FALSE)
  if (!is.null(m)) return(m)
  S <- data$list.s.nod[[t]]; n <- data$n[[t]]
  stopifnot(all(colSums(S) == 1))            # каждый узел принадлежит ровно одному процессу
  own <- max.col(t(S), ties.method = "first")
  raw <- data$list.i.mat[[t]][cbind(own, seq_along(own))]
  stopifnot(all(raw > 0))
  m <- list(n = n, own = own, raw = raw, isY = own == n + 1L,
            Ey = sum(S[n + 1, ]), Ec = sum(S[seq_len(n), , drop = FALSE]))
  assign(key, m, envir = cache); m
}
.c2_pow <- function(data, t, m, py, pc) {
  M <- data$list.i.mat[[t]]
  Mp <- M^c(rep(pc, m$n), py); Mp[M == 0] <- 0      # защита 0^0
  Ap <- Mp[m$n + 1, ]
  Bp <- colSums(Mp[seq_len(m$n), , drop = FALSE])
  ov <- m$raw^ifelse(m$isY, py, pc)
  list(Ap = Ap, Bp = Bp, Expy = sum(Ap * data$internod),
       Expc = sum(Bp * data$internod), logC = sum(log(ov)))
}
.c2_t <- function(params, data) {
  t <- as.integer(params[3])
  if (is.na(t) || t < 2 || t > length(data$n)) NA_integer_ else t
}

## V1: ожидательное + Moran (должно совпасть с bgmyc.lik)
c2_v1 <- function(params, data) {
  t <- .c2_t(params, data); if (is.na(t)) return(-Inf)
  m <- .c2_meta(data, t, data$.c2cache); w <- .c2_pow(data, t, m, params[1], params[2])
  if (w$Expy <= 0 || w$Expc <= 0) return(-Inf)
  b <- (m$Ey / w$Expy) * w$Ap + (m$Ec / w$Expc) * w$Bp
  if (any(b <= 0)) return(-Inf)
  sum(log(b) - b * data$internod)
}
## V3: размеченное + Moran
c2_v3 <- function(params, data) {
  t <- .c2_t(params, data); if (is.na(t)) return(-Inf)
  m <- .c2_meta(data, t, data$.c2cache); w <- .c2_pow(data, t, m, params[1], params[2])
  if (w$Expy <= 0 || w$Expc <= 0) return(-Inf)
  ly <- m$Ey / w$Expy; lc <- m$Ec / w$Expc
  b <- ly * w$Ap + lc * w$Bp
  m$Ey * log(ly) + m$Ec * log(lc) + w$logC - sum(b * data$internod)
}
## V4: размеченное + аналитическая маргинализация, prior 1/lambda
c2_v4 <- function(params, data) {
  t <- .c2_t(params, data); if (is.na(t)) return(-Inf)
  m <- .c2_meta(data, t, data$.c2cache); w <- .c2_pow(data, t, m, params[1], params[2])
  if (w$Expy <= 0 || w$Expc <= 0) return(-Inf)
  lgamma(m$Ey) - m$Ey * log(w$Expy) +
    lgamma(m$Ec) - m$Ec * log(w$Expc) + w$logC
}
## V2: ожидательное + свободные lambda; params = c(py, pc, t, ly, lc)
c2_v2 <- function(params, data) {
  t <- .c2_t(params, data); if (is.na(t)) return(-Inf)
  if (params[4] <= 0 || params[5] <= 0) return(-Inf)
  m <- .c2_meta(data, t, data$.c2cache); w <- .c2_pow(data, t, m, params[1], params[2])
  b <- params[4] * w$Ap + params[5] * w$Bp
  if (any(b <= 0)) return(-Inf)
  sum(log(b) - b * data$internod)
}
c2_attach <- function(data) { data$.c2cache <- new.env(parent = emptyenv()); data }
