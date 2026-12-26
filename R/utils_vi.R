# Variation of information (VI) between two partitions, in nats.
# Internal: used by partition-level summaries (VI median, credible ball).
# Pure base R; cross-checked against aricode in tests (tolerance 1e-10).
# VI = 2 * H_joint - H_A - H_B = H(A|B) + H(B|A).
#
# K1b: joint counts via tabulate() on guarded integer labels; marginals via
# .vi_entropy(). Both mirror the aricode arithmetic -sum(c*log(c))/n + log(n).
# The tabulate path changes only the summation ORDER inside H_joint
# (column-major table -> label-major key): VI may differ from the table path
# by ~1e-15; declared tolerance 1e-10. Non-integer / out-of-range labels fall
# back to table() bit-for-bit. The overflow guard keeps ka*kb within int range.

#' @noRd
.vi_entropy <- function(x) {
  n <- length(x)
  cnt <- NULL
  if (is.integer(x)) {
    k <- max(x)
    if (min(x) > 0L && k <= n) cnt <- tabulate(x, nbins = k)
  }
  if (is.null(cnt)) cnt <- table(x)
  cnt <- as.numeric(cnt[cnt > 0])
  -sum(cnt * log(cnt)) / n + log(n)
}

#' @noRd
.vi_joint <- function(a, b) {
  n <- length(a)
  cnt <- NULL
  if (is.integer(a) && is.integer(b)) {
    ka <- max(a); kb <- max(b)
    if (min(a) > 0L && min(b) > 0L && ka <= n && kb <= n &&
        as.double(ka) * kb <= .Machine$integer.max) {
      cnt <- tabulate((a - 1L) * kb + b, nbins = ka * kb)
    }
  }
  if (is.null(cnt)) cnt <- table(a, b)
  cnt <- as.numeric(cnt[cnt > 0])
  -sum(cnt * log(cnt)) / n + log(n)
}

#' @noRd
.vi <- function(a, b) {
  if (length(a) != length(b))
    stop("'a' and 'b' must have the same length.")
  n <- length(a)
  if (n == 0L)
    stop("'a' and 'b' must have positive length.")
  if (anyNA(a) || anyNA(b))
    stop("NA labels are not supported.")
  max(0, 2 * .vi_joint(a, b) - .vi_entropy(a) - .vi_entropy(b))
}