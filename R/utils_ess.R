# Effective sample size: Geyer initial positive/monotone sequence.
# Conventions replicate posterior (Vehtari et al. 2021) verbatim; verified
# against it in tests/testthat/test-ess.R (Suggests). Base R only: stats::fft,
# stats::nextn. No compiled code, no additional Imports.

# Faithful port of posterior:::should_return_NA (+ is_constant): any NA/Inf ->
# TRUE; constant up to RELATIVE tolerance .Machine$double.eps -> TRUE. Replaces
# the former exact-equality .ess_constant (which dropped NAs and used ==).
.should_return_NA <- function(x, tol = .Machine$double.eps) {
  if (anyNA(x) || any(is.infinite(x))) return(TRUE)
  r <- range(x)
  spread <- r[2L] - r[1L]
  r[1L] == r[2L] || (is.finite(spread) && spread <= tol * max(abs(r)))
}

.ess_acov <- function(x) {
  N <- length(x)
  varx <- stats::var(x)
  if (is.na(varx) || varx == 0) return(rep(0, N))
  M <- stats::nextn(N)
  yc <- c(x - mean(x), rep.int(0, 2 * M - N))
  ac <- Re(stats::fft(abs(stats::fft(yc))^2, inverse = TRUE)[seq_len(N)])
  ac / ac[1L] * varx * (N - 1) / N
}

.ess_split_chains <- function(x) {
  x <- as.matrix(x)
  niter <- NROW(x)
  if (niter == 1L) return(x)
  half <- niter / 2
  cbind(x[seq_len(floor(half)), , drop = FALSE],
        x[seq.int(ceiling(half + 1), niter), , drop = FALSE])
}

.ess_z_scale <- function(x, c = 3/8) {
  r <- rank(as.array(x), ties.method = "average")
  S <- length(r)
  z <- stats::qnorm((r - c) / (S - 2 * c + 1))
  z[is.na(x)] <- NA
  if (!is.null(dim(x))) z <- array(z, dim = dim(x), dimnames = dimnames(x))
  z
}

.ess_core <- function(x) {
  x <- as.matrix(x)
  nchains <- NCOL(x); niterations <- NROW(x)
  if (niterations < 3L || .should_return_NA(x)) return(NA_real_)
  acov <- as.matrix(apply(x, 2L, .ess_acov))
  acov_means <- rowMeans(acov)
  mean_var <- acov_means[1L] * niterations / (niterations - 1)
  var_plus <- mean_var * (niterations - 1) / niterations
  if (nchains > 1L) var_plus <- var_plus + stats::var(colMeans(x))
  
  rho_hat_t <- rep.int(0, niterations)
  t <- 0L
  rho_hat_even <- 1
  rho_hat_t[t + 1L] <- rho_hat_even
  rho_hat_odd <- 1 - (mean_var - acov_means[t + 2L]) / var_plus
  rho_hat_t[t + 2L] <- rho_hat_odd
  while (t < NROW(acov) - 5 && !is.nan(rho_hat_even + rho_hat_odd) &&
         (rho_hat_even + rho_hat_odd) > 0) {
    t <- t + 2L
    rho_hat_even <- 1 - (mean_var - acov_means[t + 1L]) / var_plus
    rho_hat_odd  <- 1 - (mean_var - acov_means[t + 2L]) / var_plus
    if ((rho_hat_even + rho_hat_odd) >= 0) {
      rho_hat_t[t + 1L] <- rho_hat_even
      rho_hat_t[t + 2L] <- rho_hat_odd
    }
  }
  max_t <- t
  if (rho_hat_even > 0) rho_hat_t[max_t + 1L] <- rho_hat_even
  
  t <- 0L
  while (t <= max_t - 4L) {
    t <- t + 2L
    if (rho_hat_t[t + 1L] + rho_hat_t[t + 2L] > rho_hat_t[t - 1L] + rho_hat_t[t]) {
      rho_hat_t[t + 1L] <- (rho_hat_t[t - 1L] + rho_hat_t[t]) / 2
      rho_hat_t[t + 2L] <- rho_hat_t[t + 1L]
    }
  }
  
  ess <- nchains * niterations
  # NB: `1:max_t` is DELIBERATE, not a seq_len() oversight. At max_t == 0 the
  # reference indexes rho_hat_t[c(1, 0)] == rho_hat_t[1], yielding tau = 2.
  # Changing it to seq_len() breaks agreement with posterior (n = 10 -> 10, not 5).
  tau_hat <- -1 + 2 * sum(rho_hat_t[1:max_t]) + rho_hat_t[max_t + 1L]
  tau_bound <- 1 / log10(ess)
  if (tau_hat < tau_bound) tau_hat <- tau_bound   # cap, as in posterior
  ess / tau_hat
}

.ess_quantile_core <- function(x, prob) {
  if (.should_return_NA(x)) return(NA_real_)
  x <- as.matrix(x)
  if (prob == 1) { len <- length(x); prob <- (len - 0.5) / len }
  q <- stats::quantile(x, prob, names = FALSE)
  I <- if (prob > 0.5) x >= q else x <= q
  .ess_core(.ess_split_chains(I))
}

.ess_basic <- function(x, split = TRUE) {
  if (isTRUE(split)) x <- .ess_split_chains(x)
  .ess_core(x)
}
.ess_bulk <- function(x) .ess_core(.ess_z_scale(.ess_split_chains(x)))
.ess_tail <- function(x) min(.ess_quantile_core(x, 0.05),
                             .ess_quantile_core(x, 0.95))
