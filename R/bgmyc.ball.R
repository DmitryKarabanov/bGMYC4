#' Credible ball of partitions around the VI median
#'
#' Smallest ball in raw variation-of-information distance around the median
#' partition that contains at least `level` of the posterior mass. Distances
#' are raw VI in nats, not normalised (the normalisation depends on the pair
#' of partitions and is not comparable across pairs).
#'
#' @param p A `"bgmycpartitions"` object from [bgmyc.partitions()].
#' @param m A `"bgmycmedian"` object for the same `p`; if `NULL`, computed by
#'   [bgmyc.median()].
#' @param level Nominal posterior mass to cover (default 0.95).
#' @return An object of class `"bgmycball"`:
#'   \item{radius}{Ball radius: raw VI in nats.}
#'   \item{level}{Nominal level.}
#'   \item{mass}{Posterior mass actually covered (>= level).}
#'   \item{n_inside}{Number of unique partitions inside the ball.}
#'   \item{inside}{Logical vector over unique partitions.}
#'   \item{nclust_range}{Range of cluster counts among partitions inside.}
#'   \item{nclust_mean}{Weighted mean cluster count inside the ball.}
#'   \item{median_row}{Row index of the median partition.}
#'   \item{n_unique}{Number of unique partitions.}
#'   \item{median_exact}{Whether the median was computed exactly (not top-K).}
#'   \item{median_mass}{Posterior weight of the median partition.}
#' @details The ball is a set of partitions, not a set of pairwise probabilities:
#'   no cutoff on the conspecificity matrix can produce it. Coverage of the true
#'   partition is a diagnostic, not a tuning target.
#' @seealso [bgmyc.partitions()], [bgmyc.median()]
#' @examples
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10, thinning = 10)
#' p <- bgmyc.partitions(res)
#' b <- bgmyc.ball(p)
#' b
#' @export
bgmyc.ball <- function(p, m = NULL, level = 0.95) {
  if (!inherits(p, "bgmycpartitions"))
    stop("bgmyc.ball() expects a 'bgmycpartitions' object (see bgmyc.partitions()).")
  if (is.null(m)) m <- bgmyc.median(p)
  if (!inherits(m, "bgmycmedian"))
    stop("'m' must be a 'bgmycmedian' object (see bgmyc.median()).")
  if (length(m$vi) != nrow(p$partitions))
    stop("'m' does not match 'p': different number of unique partitions.")
  if (level <= 0 || level > 1) stop("'level' must be in (0, 1].")
  w <- p$weights; vi <- m$vi
  o <- order(vi)
  cw <- cumsum(w[o])
  k <- which(cw >= level)[1L]
  if (is.na(k)) k <- length(vi)
  r <- vi[o][k]
  inside <- vi <= r
  kk <- apply(p$partitions[inside, , drop = FALSE], 1L, max)
  wi <- w[inside] / sum(w[inside])
  out <- list(radius = r, level = level, mass = sum(w[inside]),
              n_inside = sum(inside), inside = inside,
              nclust_range = range(kk), nclust_mean = sum(kk * wi),
              median_row = m$row, n_unique = length(vi),
              median_exact = m$exact, median_mass = w[m$row])
  class(out) <- "bgmycball"
  out
}

#' Print a VI credible ball
#'
#' @param x A `"bgmycball"` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.bgmycball <- function(x, ...) {
  cat("VI credible ball (bGMYC4)\n")
  cat("  nominal level:     ", format(x$level), "\n", sep = "")
  cat("  radius (raw VI):   ", format(x$radius, digits = 4), " nats\n", sep = "")
  cat("  mass covered:      ", format(x$mass, digits = 4), "\n", sep = "")
  cat("  median mass:       ", format(x$median_mass, digits = 4), "\n", sep = "")
  cat("  partitions inside: ", x$n_inside, " of ", x$n_unique, "\n", sep = "")
  cat("  clusters inside:   ", x$nclust_range[1], "-", x$nclust_range[2],
      " (weighted mean ", format(x$nclust_mean, digits = 4), ")\n", sep = "")
  if (!isTRUE(x$median_exact))
    cat("  note: median computed by top-K approximation\n")
  invisible(x)
}
