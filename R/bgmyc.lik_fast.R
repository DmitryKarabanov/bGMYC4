#' Fast profile GMYC log-likelihood (opt-in)
#'
#' A drop-in alternative for the `likelihood` argument of [bgmyc.gibbs()],
#' [bgmyc.singlephy()], [bgmyc.multiphylo()] and [bgmyc.chains()]. Returns the
#' same profile log-likelihood as [bgmyc.lik()] without materialising the matrix
#' of powered lineage counts.
#'
#' @param params Numeric vector `c(py, pc, t)`.
#' @param data Output of [bgmyc.dataprep()], as passed by the sampler.
#' @details Powers are taken only over the distinct values of the coalescent
#'   block; column sums of the powered block come from a single BLAS call on a
#'   precomputed table of value counts, and the Yule row is handled separately.
#'   Because the profile rates take only two distinct values, the total rate per
#'   interval is `lambda_c * cs + lambda_y * last`, so no large intermediate
#'   matrix is built. Tables are built lazily on first visit to a threshold and
#'   cached in an environment that [bgmyc.gibbs()] attaches to its local copy of
#'   `data`. The function falls back to [bgmyc.lik()] bit-for-bit when no cache is
#'   present, when the threshold has no multi-tip species, and when the value
#'   alphabet is large relative to the number of species. The reformulation
#'   changes the summation order: in validation runs sampled parameters,
#'   acceptance rates and conspecificity matrices were bit-identical, while the
#'   log-posterior column differed by at most `4.6e-13`. The default likelihood
#'   is unchanged.
#' @return Log-likelihood (scalar); `-Inf` for invalid states.
#' @seealso [bgmyc.lik()]
#' @examples
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10,
#'                        likelihood = bgmyc.lik_fast)
#' @export
bgmyc.lik_fast <- function(params, data) {
  t_idx <- as.integer(params[3])
  if (is.na(t_idx) || t_idx < 2 || t_idx > length(data$n)) return(-Inf)
  cache <- data$.fastcache
  if (is.null(cache)) return(bgmyc.lik(params, data))
  tb <- .fast_tab(data, t_idx, cache)
  if (isFALSE(tb)) return(bgmyc.lik(params, data))
  
  x <- data$internod
  pvc <- tb$vc^params[2]
  pvc[tb$vc == 0] <- 0          # empty intervals contribute zero rate, even at pc = 0
  pvy <- tb$vy^params[1]
  pvy[tb$vy == 0] <- 0
  
  cs   <- as.numeric(crossprod(tb$cnt, pvc))
  last <- pvy[tb$iy]
  denom_c <- sum(cs * x)
  denom_y <- sum(last * x)
  if (denom_c <= 0 || denom_y <= 0) return(-Inf)
  
  b <- (tb$num_c / denom_c) * cs + (tb$num_y / denom_y) * last
  if (any(b <= 0)) return(-Inf)
  out <- sum(log(b) - b * x)
  if (!is.finite(out)) return(-Inf)
  out
}

# Alphabet cap relative to the number of multi-tip species. Measured: element-wise
# power ~30-65 ns, BLAS multiply-add ~1 ns, so the table pays off while
# length(vc) < ~30 * n; 10 leaves a margin and bounds extra memory per threshold.
.FAST_CAP <- 10L

#' @noRd
.fast_tab <- function(data, ti, cache) {
  key <- as.character(ti)
  tb <- get0(key, envir = cache, inherits = FALSE)
  if (!is.null(tb)) return(tb)
  tb <- .fast_build(data, ti)
  assign(key, tb, envir = cache)
  tb
}

#' @noRd
.fast_build <- function(data, ti) {
  n <- data$n[[ti]]
  if (n < 1L) return(FALSE)
  mat <- data$list.i.mat[[ti]]
  blk <- mat[seq_len(n), , drop = FALSE]
  vc <- sort(unique(as.vector(blk)))
  L <- length(vc)
  if (L > .FAST_CAP * n) return(FALSE)
  NN <- ncol(mat)
  idx <- match(blk, vc); dim(idx) <- dim(blk)
  key <- (rep(seq_len(NN), each = n) - 1L) * L + as.vector(idx)
  # as.double() is essential: crossprod() would coerce an integer table on every call.
  cnt <- matrix(as.double(tabulate(key, nbins = NN * L)), nrow = L, ncol = NN)
  sn <- data$list.s.nod[[ti]]
  vy <- sort(unique(mat[n + 1L, ]))
  iy <- match(mat[n + 1L, ], vy)
  list(vc = vc, cnt = cnt, vy = vy, iy = iy,
       num_c = sum(sn[seq_len(n), , drop = FALSE]),
       num_y = sum(sn[n + 1L, ]))
}
