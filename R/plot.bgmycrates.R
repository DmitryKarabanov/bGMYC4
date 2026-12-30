#' Diagnostic plots of coalescent vs Yule rates
#'
#' 2x2 panel of `lambda.coal / lambda.div.mod` (trace, log10 trace, histograms).
#' Values near 1 indicate an indistinct threshold and unreliable delimitation.
#' Note the denominator: it is the speciation rate at the threshold
#' (`lambda.div.mod`), not the Yule rate constant `lambda.div`.
#' @param x A `"bgmycrates"` object from [checkrates()].
#' @param ... Unused.
#' @details The traces are drawn over the fixed ranges `[-1, 3]` (log10) and
#'   `[-10, 100]` (raw ratio). A range is widened only when the data fall outside
#'   it, so no sample is clipped; data inside the ranges are drawn as before.
#'   Rows with a non-finite ratio (an `NA` threshold or `lambda.coal = NA`) are
#'   skipped by the histograms; if no finite ratio remains, the function reports
#'   this and draws nothing.
#' @return No return value; called for side effects.
#' @export
plot.bgmycrates <- function(x, ...) {
  r  <- x[, "lambda.coal"] / x[, "lambda.div.mod"]
  lr <- log(r, base = 10)
  if (!any(is.finite(lr))) {
    message("plot.bgmycrates(): no finite lambda.coal / lambda.div.mod ratio to plot.")
    return(invisible(NULL))
  }
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mfrow = c(2, 2))
  plot(lr, ylim = .rates_ylim(lr, -1, 3),
       xlab = "mcmc samples", ylab = "log(coalescence rate/Yule rate)")
  plot(r, ylim = .rates_ylim(r, -10, 100),
       xlab = "mcmc samples", ylab = "coalescence rate/Yule rate")
  hist(lr, breaks = 20, xlab = "log(coalescence rate/Yule rate)", main = NULL)
  hist(r,  breaks = 20, xlab = "coalescence rate/Yule rate", main = NULL)
}

#' Keep the documented axis range; widen it only when the data fall outside.
#' @noRd
.rates_ylim <- function(v, lo, hi) {
  f <- v[is.finite(v)]
  if (!length(f)) return(c(lo, hi))
  range(c(lo, hi, f))
}
