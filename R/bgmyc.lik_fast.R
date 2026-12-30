#' Fast profile GMYC log-likelihood (default since 4.4.0)
#'
#' The default `likelihood` of [bgmyc.singlephy()], [bgmyc.multiphylo()] and
#' [bgmyc.chains()] since K2 (4.4.0); also usable directly in [bgmyc.gibbs()].
#' Returns the same profile log-likelihood as [bgmyc.lik()] without materialising
#' the matrix of powered lineage counts. [bgmyc.lik()] is untouched and remains
#' the documented bit-for-bit 4.3.x reproduction path.
#'
#' @param params Numeric vector `c(py, pc, t)`.
#' @param data Output of [bgmyc.dataprep()], as passed by the sampler.
#' @details Powers are taken only over the distinct values of the coalescent
#'   block; column sums come from one BLAS call on a table of value counts, and
#'   the Yule row is handled separately. Tables are built lazily per threshold
#'   and cached; ineligible thresholds are memoised and fall back to
#'   [bgmyc.lik()] bit-for-bit.
#'
#'   Eligibility is governed by an alphabet cap (`L <= cap * n`, default 20,
#'   `options(bgmyc.fast_cap=)`) and by memory ceilings: a single table above
#'   `options(bgmyc.fast_table_max=)` (default 128 MiB) is ineligible, and a cache
#'   above `options(bgmyc.fast_mem_max=)` (default 4 GiB) admits no new tables.
#'   Measured: the cap trades fallback share against cache pressure; 20 is
#'   neutral on small trees and ~23% faster on 600-tip trees, while caps below
#'   10 are markedly slower on large trees. Bookkeeping lives in one internal
#'   `.meta` sub-environment, so the cache still holds only threshold entries.
#'   Invalid or non-positive values of the three options fall back to their defaults.
#'   The reformulation changes summation order only: samples and acceptance
#'   are bit-identical, log-posterior differs by at most `1e-12`.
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

# Alphabet cap. Measured (K1b-3): caps 2/4/6 are markedly slower on large trees
# (traffic sits at L/n 2..10); 20 is neutral on 215/220 tips and ~23% faster on 601.
.FAST_CAP <- 20L

#' @noRd
.fast_cap <- function() {
  v <- suppressWarnings(as.numeric(getOption("bgmyc.fast_cap", .FAST_CAP))[1L])
  if (is.na(v) || v <= 0) .FAST_CAP else v
}

#' @noRd
.fast_table_max <- function() {
  v <- suppressWarnings(as.numeric(getOption("bgmyc.fast_table_max", 128 * 1024^2))[1L])
  if (is.na(v) || v <= 0) 128 * 1024^2 else v
}
#' @noRd
.fast_mem_max   <- function() {
  v <- suppressWarnings(as.numeric(getOption("bgmyc.fast_mem_max", 4096 * 1024^2))[1L])
  if (is.na(v) || v <= 0) 4096 * 1024^2 else v
}

# Bookkeeping: one dot-prefixed sub-env, invisible to ls(); the cache itself
# keeps the original contract (threshold keys -> list or FALSE).
#' @noRd
.fast_meta <- function(cache) {
  m <- get0(".meta", cache, inherits = FALSE)
  if (is.null(m)) { m <- new.env(parent = emptyenv()); assign(".meta", m, envir = cache) }
  m
}
#' @noRd
.cache_bytes <- function(cache) get0(".bytes", .fast_meta(cache), inherits = FALSE, ifnotfound = 0)

#' @noRd
.fast_tab <- function(data, ti, cache) {
  key <- as.character(ti)
  tb <- get0(key, envir = cache, inherits = FALSE)
  if (!is.null(tb)) return(tb)                       # hit path unchanged from 4.3.x
  tb <- .fast_build(data, ti)
  if (isFALSE(tb)) { assign(key, FALSE, envir = cache); return(FALSE) }  # permanent: memoise
  b <- tb$bytes
  if (.cache_bytes(cache) + b > .fast_mem_max()) return(FALSE)           # transient: do not memoise
  assign(key, tb, envir = cache)
  assign(".bytes", .cache_bytes(cache) + b, envir = .fast_meta(cache))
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
  if (L > .fast_cap() * n) return(FALSE)
  NN <- ncol(mat)
  if (as.double(L) * NN * 8 > .fast_table_max()) return(FALSE)
  if (as.double(L) * NN > .Machine$integer.max) return(FALSE)  # key/nbins are 32-bit integer; refuse -> fallback
  idx <- match(blk, vc); dim(idx) <- dim(blk)
  key <- (rep(seq_len(NN), each = n) - 1L) * L + as.vector(idx)
  # as.double() is essential: crossprod() would coerce an integer table on every call.
  cnt <- matrix(as.double(tabulate(key, nbins = NN * L)), nrow = L, ncol = NN)
  sn <- data$list.s.nod[[ti]]
  vy <- sort(unique(mat[n + 1L, ]))
  iy <- match(mat[n + 1L, ], vy)
  bytes <- (length(cnt) + length(vc) + length(vy) + length(iy)) * 8
  list(vc = vc, cnt = cnt, vy = vy, iy = iy,
       num_c = sum(sn[seq_len(n), , drop = FALSE]),
       num_y = sum(sn[n + 1L, ]), bytes = bytes)
}