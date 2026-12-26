#' Branching rates and model-fit diagnostics
#'
#' Recomputes the Yule and coalescent branching rates for every retained MCMC
#' sample. GMYC assumes the two processes act on very different time scales
#' (roughly an order of magnitude apart); if the rates are similar, the
#' threshold is indistinct and results unreliable.
#'
#' @param result A `"singlebgmyc"` or `"multibgmyc"` object.
#' @param dat Optional output of [bgmyc.dataprep()] for `result$tree`, to avoid
#'   preparing the same tree again. **Single-tree results only**: for a
#'   `"multibgmyc"` pool every tree is prepared in turn, and passing `dat` is an
#'   error (a list of preparations for a large pool would be enormous).
#' @return Object of class `"bgmycrates"`: matrix with columns `p.div`, `p.coal`,
#'   `threshold`, `lambda.div`, `lambda.coal`, `lambda.div.mod`. The last is
#'   `lambda.div * t^p.div / t`, i.e. the fold change in speciation rate from
#'   the root to the last speciation event (Reid & Carstens 2012).
#'   Rows with a threshold outside `2..Nnode` (or `NA`) are `NA`; a threshold
#'   with no multi-tip species gives `lambda.coal = NA`.
#' @details Samples are grouped by threshold and each denominator is collapsed
#'   over the alphabet of lineage counts, so the cost follows the number of
#'   distinct thresholds rather than the number of samples. Empty intervals
#'   contribute zero rate for any exponent, including `p = 0` (`0^0` is treated
#'   as 0, not 1).
#' @examples
#' set.seed(123)
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10, thinning = 10)
#' rates <- checkrates(res)
#' plot(rates)
#'
#' ## single tree: reuse an existing preparation
#' rates2 <- checkrates(res, dat = bgmyc.dataprep(res$tree))
#' @export
checkrates <- function(result, dat = NULL) {
  is_multi <- inherits(result, "multibgmyc")
  if (is_multi) {
    if (!is.null(dat))
      stop("dat= is supported for single-tree results only; for a pool each tree is prepared in turn.")
    trees <- lapply(result, function(r) r[["tree"]])
    pars  <- lapply(result, function(r) r[["par"]])
  } else if (inherits(result, "singlebgmyc")) {
    trees <- list(result[["tree"]]); pars <- list(result[["par"]])
  } else stop("result must be a 'singlebgmyc' or 'multibgmyc' object.")
  
  if (!is.null(dat)) {
    if (!is.list(dat) || any(vapply(c("n", "list.s.nod", "list.i.mat", "internod"),
                                    function(f) is.null(dat[[f]]), logical(1))))
      stop("dat must be the output of bgmyc.dataprep().")
    if (!identical(dat[["tree"]], result[["tree"]]))
      stop("dat does not match result$tree (expected bgmyc.dataprep(result$tree)).")
  }
  
  nrows <- vapply(pars, nrow, integer(1))
  BR <- matrix(NA_real_, sum(nrows), 6L)
  pos <- 0L
  for (i in seq_along(trees)) {
    if (is_multi) message("Processing tree ", i, " of ", length(trees))
    d <- if (!is.null(dat)) dat else bgmyc.dataprep(trees[[i]])
    P <- pars[[i]]
    lam <- .cr_tree(P, d)
    idx <- pos + seq_len(nrows[i])
    BR[idx, 1:3] <- P[, 1:3, drop = FALSE]
    BR[idx, 4] <- lam[, 1]; BR[idx, 5] <- lam[, 2]
    pos <- pos + nrows[i]
  }
  BR[, 6] <- BR[, 4] * ((BR[, 3]^BR[, 1]) / BR[, 3])
  colnames(BR) <- c("p.div", "p.coal", "threshold", "lambda.div", "lambda.coal", "lambda.div.mod")
  class(BR) <- "bgmycrates"
  BR
}