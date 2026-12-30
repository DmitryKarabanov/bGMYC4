## 2.0c-ii: сэмплеры для дизайна C2. ПАКЕТ НЕ МЕНЯЕТСЯ.
## sampler3 зеркалит bgmyc.gibbs (порядок RNG: предложение -> runif, j=1,2,3).

c2_start <- function(tr, py1, py2, pc1, pc2, t1, t2) {
  NN <- tr$Nnode
  c(max(1e-3, (py1 + py2)/2), max(1e-3, (pc1 + pc2)/2),
    round(max(2, (max(2, t1) + min(t2, NN))/2)))
}

c2_sampler3 <- function(data, m, burnin, thinning, py1, py2, pc1, pc2, t1, t2,
                        scale, start, likelihood, prior = bgmyc.prior) {
  stopifnot(m >= 1, burnin >= 0, thinning >= 1, m > burnin + thinning)
  NN <- data$tree$Nnode
  data$.fastcache <- new.env(parent = emptyenv())
  data$.c2cache   <- new.env(parent = emptyenv())
  vth <- matrix(0, nrow = m, ncol = 4)
  th0 <- start
  f0 <- likelihood(th0, data) + prior(th0, py1, py2, pc1, pc2, t1, t2)
  if (!is.finite(f0)) stop("Initial state has zero posterior density.")
  arate <- numeric(3)
  for (i in seq_len(m)) {
    for (j in 1:3) {
      th1 <- th0
      if (j == 1)      th1[1] <- rgamma(1, shape = scale[1], rate = scale[1]/th0[1])
      else if (j == 2) th1[2] <- rgamma(1, shape = scale[2], rate = scale[2]/th0[2])
      else             th1[3] <- round(th0[3] + rnorm(1) * scale[3])
      if (j < 3) {
        f1 <- likelihood(th1, data) + prior(th1, py1, py2, pc1, pc2, t1, t2)
        acc <- exp(f1 - f0) *
          (dgamma(th0[j], shape = scale[j], rate = scale[j]/th1[j]) /
             dgamma(th1[j], shape = scale[j], rate = scale[j]/th0[j]))
      } else {
        f1 <- if (th1[3] >= 2 && th1[3] <= NN)
          likelihood(th1, data) + prior(th1, py1, py2, pc1, pc2, t1, t2) else -Inf
        acc <- exp(f1 - f0)
      }
      if (is.nan(acc)) acc <- 0
      if (acc > 1) acc <- 1
      u <- runif(1) < acc
      if (u) { th0 <- th1; f0 <- f1 }
      arate[j] <- arate[j] + u
    }
    vth[i, 1:3] <- th0; vth[i, 4] <- f0
  }
  keep <- seq(burnin + thinning, m, by = thinning)
  out <- list(par = vth[keep, , drop = FALSE], accept = arate/m,
              tree = data$tree, mrca = data$mrca.nodes,
              priors = c(py1=py1, py2=py2, pc1=pc1, pc2=pc2, t1=t1, t2=t2))
  class(out) <- "singlebgmyc"; out
}

##_prior5 = prior3 + Jeffreys 1/lambda (несобственный, апостериор собственный: E>=1)
c2_prior5 <- function(params, py1, py2, pc1, pc2, t1, t2) {
  if (params[4] <= 0 || params[5] <= 0) return(-Inf)
  bgmyc.prior(params[1:3], py1, py2, pc1, pc2, t1, t2) - log(params[4]) - log(params[5])
}

## params = c(py, pc, t, ly, lc); scale = 5 чисел (shape для 1,2,4,5; sd для 3)
c2_sampler5 <- function(data, m, burnin, thinning, py1, py2, pc1, pc2, t1, t2,
                        scale, start, likelihood = c2_v2) {
  NN <- data$tree$Nnode
  data$.c2cache <- new.env(parent = emptyenv())
  vth <- matrix(0, nrow = m, ncol = 6)
  th0 <- start
  f0 <- likelihood(th0, data) + c2_prior5(th0, py1, py2, pc1, pc2, t1, t2)
  if (!is.finite(f0)) stop("Initial state has zero posterior density.")
  arate <- numeric(5)
  for (i in seq_len(m)) {
    for (j in 1:5) {
      th1 <- th0
      if (j == 3) {
        th1[3] <- round(th0[3] + rnorm(1) * scale[3])
        f1 <- if (th1[3] >= 2 && th1[3] <= NN)
          likelihood(th1, data) + c2_prior5(th1, py1, py2, pc1, pc2, t1, t2) else -Inf
        acc <- exp(f1 - f0)
      } else {
        th1[j] <- rgamma(1, shape = scale[j], rate = scale[j]/th0[j])
        f1 <- likelihood(th1, data) + c2_prior5(th1, py1, py2, pc1, pc2, t1, t2)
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
  ## par оставляем 4-колоночным (py,pc,t,logpost) — совместимо с bgmyc.partitions
  out <- list(par = vth[keep, c(1,2,3,6), drop = FALSE],
              lambda = vth[keep, 4:5, drop = FALSE],
              accept = arate/m, tree = data$tree, mrca = data$mrca.nodes,
              priors = c(py1=py1, py2=py2, pc1=pc1, pc2=pc2, t1=t1, t2=t2))
  class(out) <- "singlebgmyc"; out
}

## Перевзвешивание V3 -> V4 (точное тождество)
c2_reweight <- function(par3, ntip) {
  t <- par3[, 3]; Ey <- t - 1; Ec <- ntip - t
  gE <- function(E) lgamma(E) - E*log(E) + E
  w <- exp(gE(Ey) + gE(Ec)); w / sum(w)
}