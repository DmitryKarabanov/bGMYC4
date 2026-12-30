#' Posterior distribution of species partitions
#'
#' Extracts the partition-level posterior from the output of
#' [bgmyc.singlephy()] or [bgmyc.multiphylo()]. Every retained MCMC sample
#' defines a partition of the tips deterministically through its threshold
#' (an integer number of species). Identical partitions are deduplicated and
#' their frequencies become posterior weights. This layer underlies
#' [spec.probmat()] (pairwise marginal probabilities) and [bgmyc.spec()]
#' (cluster-level probabilities) and is the input for partition-level
#' summaries such as the VI median.
#'
#' @param res A `"singlebgmyc"` or `"multibgmyc"` object.
#' @return An object of class `"bgmycpartitions"`:
#'   \item{tips}{Tip labels in reference order (for pooled results, the tip
#'     order of the first tree, as in [spec.probmat()]).}
#'   \item{partitions}{Integer matrix with one row per unique partition and
#'     columns aligned with `tips`. Cluster labels are canonical integers
#'     `1..k`, numbered by first appearance along `tips`; identical partitions
#'     from different trees therefore share the same row.}
#'   \item{counts}{Integer frequencies of the unique partitions.}
#'   \item{weights}{Posterior weights `counts / n_samples`; sum to 1.}
#'   \item{sample_index}{Integer vector of length `n_samples`: the row of
#'     `partitions` for each retained sample, ordered tree by tree. The
#'     per-sample partitions are `partitions[sample_index, , drop = FALSE]`.}
#'   \item{provenance}{Data frame with columns `tree`, `threshold`, `count`,
#'     `row`: which (tree, threshold) pairs contributed to each unique row.}
#'   \item{n_samples}{Total number of retained samples.}
#'   \item{n_unique}{Number of unique partitions.}
#' @details The function is deterministic and uses no random numbers: calling
#'   it twice on the same object returns identical results. Partitions are
#'   built with the same internal helpers as [spec.probmat()], so the
#'   pairwise matrix can be reconstructed from the weighted partitions up to
#'   floating-point tolerance. For pooled results with unequal numbers of
#'   samples per tree, a warning is issued (trees are then weighted by sample
#'   count, as in [spec.probmat()]). 
#'   Samples whose threshold is `NA`, non-integer, or outside `1..Nnode` cause
#'   an error: the per-sample partition layer cannot silently drop samples.
#' @seealso [spec.probmat()], [bgmyc.spec()], [bgmyc.point()]
#' @examples
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10, thinning = 10)
#' p <- bgmyc.partitions(res)
#' p
#' sum(p$weights)
#' @export
bgmyc.partitions <- function(res) {
  .require_mrca(res, "bgmyc.partitions()")
  if (inherits(res, "singlebgmyc")) {
    trees <- list(res)
  } else if (inherits(res, "multibgmyc")) {
    trees <- res
  } else {
    stop("bgmyc.partitions() expects a 'singlebgmyc' or 'multibgmyc' object.")
  }
  ref <- trees[[1]]$tree$tip.label
  n <- length(ref)
  samp_vec <- vapply(trees, function(r) nrow(r$par), integer(1))
  if (length(trees) > 1L && length(unique(samp_vec)) > 1L)
    warning("Trees contributed unequal numbers of samples; ",
            "pooled partitions then weight trees by sample count. ",
            "Use identical mcmc/burnin/thinning for equal-weight model averaging (Reid & Carstens 2012).")
  
  blocks <- vector("list", length(trees))
  prov_tree <- integer(0); prov_thr <- integer(0); prov_cnt <- integer(0)
  sample_index <- integer(sum(samp_vec))
  pos <- 0L        # position in the sample stream
  row_offset <- 0L # rows accumulated in blocks
  for (q in seq_along(trees)) {
    r <- trees[[q]]
    tr <- r$tree
    numtip <- length(tr$tip.label)
    ord <- match(ref, tr$tip.label)
    if (anyNA(ord))
      stop("All trees must share the same tip label set (prune or rename tips before analysis).")
    desc <- .tip_descendants(tr)
    freq <- table(factor(r$par[, 3], levels = seq_len(tr$Nnode)))
    ndrop <- nrow(r$par) - sum(freq)
    if (ndrop > 0L)
      stop("bgmyc.partitions(): tree ", q, " has ", ndrop,
           " sample(s) with NA or out-of-range thresholds; ",
           "the partitions layer requires valid integer thresholds.")
    keep <- as.integer(names(freq[freq > 0]))
    cnt <- as.integer(freq[freq > 0])
    Pq <- matrix(0L, nrow = length(keep), ncol = n, dimnames = list(NULL, ref))
    for (i in seq_along(keep)) {
      cid <- .threshold_clusters(r, keep[i], desc, numtip)
      cid <- cid[ord]                     # reference tip order
      Pq[i, ] <- match(cid, unique(cid))  # canonical cluster labels
    }
    blocks[[q]] <- Pq
    prov_tree <- c(prov_tree, rep.int(q, length(keep)))
    prov_thr <- c(prov_thr, keep)
    prov_cnt <- c(prov_cnt, cnt)
    thr <- as.integer(r$par[, 3])
    sample_index[pos + seq_len(samp_vec[q])] <- row_offset + match(thr, keep)
    pos <- pos + samp_vec[q]
    row_offset <- row_offset + length(keep)
  }
  
  P_all <- do.call(rbind, blocks)
  key <- do.call(paste, c(as.data.frame(P_all), sep = ","))
  first <- !duplicated(key)
  row_of <- match(key, key[first])
  P <- P_all[first, , drop = FALSE]
  rownames(P) <- NULL
  n_samples <- sum(samp_vec)
  sample_index <- row_of[sample_index]              # per-sample -> unique row
  # frequencies are counted per SAMPLE, not per unique threshold
  counts <- tabulate(sample_index, nbins = nrow(P))
  provenance <- data.frame(tree = prov_tree, threshold = prov_thr,
                           count = prov_cnt, row = row_of)
  stopifnot(sum(counts) == n_samples, length(sample_index) == n_samples)
  out <- list(tips = ref, partitions = P, counts = counts,
              weights = counts / n_samples, sample_index = sample_index,
              provenance = provenance, n_samples = n_samples,
              n_unique = nrow(P))
  class(out) <- "bgmycpartitions"
  out
}

#' Print a posterior partition distribution
#'
#' @param x A `"bgmycpartitions"` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.bgmycpartitions <- function(x, ...) {
  k <- apply(x$partitions, 1L, max)
  cat("Posterior partitions (bGMYC4)\n")
  cat("  tips:              ", length(x$tips), "\n", sep = "")
  cat("  retained samples:  ", x$n_samples, "\n", sep = "")
  cat("  unique partitions: ", x$n_unique, "\n", sep = "")
  cat("  clusters per partition: mean ", format(sum(k * x$weights), digits = 4),
      ", range [", min(k), ", ", max(k), "]\n", sep = "")
  top <- order(x$weights, decreasing = TRUE)[seq_len(min(5L, x$n_unique))]
  cat("  most probable partitions:\n")
  for (i in top)
    cat("    row ", i, ": weight ", format(x$weights[i], digits = 4),
        ", ", k[i], " clusters\n", sep = "")
  invisible(x)
}

# Reconstruct the pairwise conspecificity matrix from weighted partitions.
# Internal: used in tests and protocol-B checks (gate: max diff <= 1e-10).
#' @noRd
.partitions_probmat <- function(obj) {
  n <- length(obj$tips)
  pm <- matrix(0, n, n, dimnames = list(obj$tips, obj$tips))
  for (u in seq_len(nrow(obj$partitions))) {
    cid <- obj$partitions[u, ]
    w <- obj$weights[u]
    for (k in unique(cid)) {
      idx <- which(cid == k)
      pm[idx, idx] <- pm[idx, idx] + w
    }
  }
  pm
}