# Rank-normalized split-Rhat (Vehtari et al. 2021), base R only.
# Conventions replicate posterior verbatim; verified in tests/testthat/test-rhat.R
# (Suggests). Reuses .ess_split_chains / .ess_z_scale / .should_return_NA from
# utils_ess.R. No compiled code, no additional Imports.

# Fold draws around the pooled median (all chains together). posterior:::fold_draws.
.fold_draws <- function(x) {
  abs(x - stats::median(x))
}

# B/W Rhat on an iterations x chains matrix. posterior:::.rhat verbatim, with
# matrixStats::colMeans2/colVars replaced by base colMeans/var (same n-1 sample
# variance, same center = chain mean).
.rhat_core <- function(x) {
  x <- as.matrix(x)
  if (.should_return_NA(x)) return(NA_real_)
  niterations <- NROW(x)
  chain_mean  <- colMeans(x)
  chain_var   <- apply(x, 2L, stats::var)
  var_between <- niterations * stats::var(chain_mean)
  var_within  <- mean(chain_var)
  sqrt((var_between / var_within + niterations - 1) / niterations)
}

# Basic split-Rhat on the raw scale (posterior::rhat_basic).
.rhat_basic <- function(x, split = TRUE) {
  if (isTRUE(split)) x <- .ess_split_chains(x)
  .rhat_core(x)
}

# Rank-normalized bulk component (first term of posterior::rhat).
.rhat_bulk <- function(x) .rhat_core(.ess_z_scale(.ess_split_chains(x)))

# Rank-normalized folded component (second term of posterior::rhat).
.rhat_folded <- function(x) .rhat_core(.ess_z_scale(.ess_split_chains(.fold_draws(x))))

# Improved Rhat = max(bulk, folded); NA propagates (no na.rm), exactly as posterior.
.rhat <- function(x) max(.rhat_bulk(x), .rhat_folded(x))
