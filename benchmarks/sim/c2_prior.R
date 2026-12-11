## 2.0c: лог-равномерный приор на lambda. ЗАМЕНЯЕТ версию с приором Джеффриса
## (несобственный апостериор V2 при наличии синглтонов, подтверждено 09.12).

c2_attach <- function(data, decades = 4) {
  T <- max(ape::branching.times(data$tree))
  data$.c2cache <- new.env(parent = emptyenv())
  data$.c2T <- T; data$.c2L <- 10^(-decades)/T; data$.c2U <- 10^decades/T
  data$.c2K <- 2*log(log(data$.c2U/data$.c2L))
  data
}
.c2_lgdiff <- function(E, Ex, L, U) {          # log[pgamma(U*Ex,E)-pgamma(L*Ex,E)]
  aL <- L*Ex; aU <- U*Ex
  if (aL > E) {
    uL <- pgamma(aL, E, lower.tail = FALSE, log.p = TRUE)
    uU <- pgamma(aU, E, lower.tail = FALSE, log.p = TRUE)
    return(uL + log1p(-exp(uU - uL)))
  }
  lU <- pgamma(aU, E, log.p = TRUE); lL <- pgamma(aL, E, log.p = TRUE)
  lU + log1p(-exp(lL - lU))
}
c2_v4 <- function(params, data) {
  t <- .c2_t(params, data); if (is.na(t)) return(-Inf)
  m <- .c2_meta(data, t, data$.c2cache); w <- .c2_pow(data, t, m, params[1], params[2])
  if (w$Expy <= 0 || w$Expc <= 0) return(-Inf)
  dy <- .c2_lgdiff(m$Ey, w$Expy, data$.c2L, data$.c2U)
  dc <- .c2_lgdiff(m$Ec, w$Expc, data$.c2L, data$.c2U)
  if (!is.finite(dy) || !is.finite(dc)) return(-Inf)
  lgamma(m$Ey) - m$Ey*log(w$Expy) + lgamma(m$Ec) - m$Ec*log(w$Expc) +
    w$logC + dy + dc - data$.c2K
}
c2_prior5 <- function(params, data, py1, py2, pc1, pc2, t1, t2) {
  L <- data$.c2L; U <- data$.c2U
  if (params[4] < L || params[4] > U || params[5] < L || params[5] > U) return(-Inf)
  bgmyc.prior(params[1:3], py1, py2, pc1, pc2, t1, t2) -
    log(params[4]) - log(params[5]) - data$.c2K
}
c2_sampler5 <- function(data, m, burnin, thinning, py1, py2, pc1, pc2, t1, t2,
                        scale, start, likelihood = c2_v2) {
  if (is.null(data$.c2cache)) stop("Сначала c2_attach(bgmyc.dataprep(tr)).")
  stopifnot(m >= 1, burnin >= 0, thinning >= 1, m > burnin + thinning)
  NN <- data$tree$Nnode
  vth <- matrix(0, m, 6); th0 <- start
  f0 <- likelihood(th0, data) + c2_prior5(th0, data, py1, py2, pc1, pc2, t1, t2)
  if (!is.finite(f0)) stop("Initial state has zero posterior density.")
  arate <- numeric(5)
  for (i in seq_len(m)) {
    for (j in 1:5) {
      th1 <- th0
      if (j == 3) {
        th1[3] <- round(th0[3] + rnorm(1)*scale[3])
        f1 <- if (th1[3] >= 2 && th1[3] <= NN)
          likelihood(th1, data) + c2_prior5(th1, data, py1, py2, pc1, pc2, t1, t2) else -Inf
        acc <- exp(f1 - f0)
      } else {
        th1[j] <- rgamma(1, shape = scale[j], rate = scale[j]/th0[j])
        f1 <- likelihood(th1, data) + c2_prior5(th1, data, py1, py2, pc1, pc2, t1, t2)
        acc <- exp(f1 - f0) *
          (dgamma(th0[j], shape = scale[j], rate = scale[j]/th1[j]) /
             dgamma(th1[j], shape = scale[j], rate = scale[j]/th0[j]))
      }
      if (is.nan(acc)) acc <- 0
      if (acc > 1) acc <- 1
      u <- runif(1) < acc
      if (u) { th0 <- th1; f0 <- f1 }
      arate[j] <- arate[j] + u
    }
    vth[i, 1:5] <- th0; vth[i, 6] <- f0
  }
  keep <- seq(burnin + thinning, m, by = thinning)
  out <- list(par = vth[keep, c(1,2,3,6), drop = FALSE],
              lambda = vth[keep, 4:5, drop = FALSE], accept = arate/m,
              tree = data$tree, mrca = data$mrca.nodes,
              priors = c(py1=py1,py2=py2,pc1=pc1,pc2=pc2,t1=t1,t2=t2))
  class(out) <- "singlebgmyc"; out
}
c2_gap43 <- function(params, data) {           # точная разность V4 - V3
  t <- as.integer(params[3])
  m <- .c2_meta(data, t, data$.c2cache); w <- .c2_pow(data, t, m, params[1], params[2])
  gE <- function(E) lgamma(E) - E*log(E) + E
  gE(m$Ey) + gE(m$Ec) +
    .c2_lgdiff(m$Ey, w$Expy, data$.c2L, data$.c2U) +
    .c2_lgdiff(m$Ec, w$Expc, data$.c2L, data$.c2U) - data$.c2K
}