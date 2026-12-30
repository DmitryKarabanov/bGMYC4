# Label-invariant per-sample quantities for convergence diagnostics (2.1c).
# Quantities: threshold, logpost, cluster size of focal tips, singleton flag,
# pairwise conspecificity. All are invariant to permutation of cluster labels,
# so they stay comparable across chains even under label switching.
# Partitions are obtained from the validated bgmyc.partitions() machinery.

# P: integer matrix, rows = partitions, cols = tips, entries = cluster labels
# (any labeling). focal_idx: tip column indices for cluster-size/singleton.
# pair_a, pair_b: tip column-index pairs for conspecificity. Returns a numeric
# matrix with columns size_1..F, singleton_1..F, cspec_1..P. Invariant under
# any per-row permutation of the cluster labels.
.partition_quantities <- function(P, focal_idx, pair_a = integer(0), pair_b = integer(0)) {
  P <- as.matrix(P)
  nU <- nrow(P)
  nf <- length(focal_idx); np <- length(pair_a)
  stopifnot(length(pair_b) == np)
  ncol_out <- 2L * nf + np
  Q <- matrix(NA_real_, nU, ncol_out)
  cn <- character(ncol_out)
  cc <- 0L
  for (f in seq_len(nf)) {
    lab <- P[, focal_idx[f]]
    sz <- vapply(seq_len(nU), function(u) sum(P[u, ] == lab[u]), numeric(1))
    cc <- cc + 1L; Q[, cc] <- sz;                   cn[cc] <- paste0("size_", f)
    cc <- cc + 1L; Q[, cc] <- as.numeric(sz == 1);  cn[cc] <- paste0("singleton_", f)
  }
  for (q in seq_len(np)) {
    cc <- cc + 1L
    Q[, cc] <- as.numeric(P[, pair_a[q]] == P[, pair_b[q]])
    cn[cc] <- paste0("cspec_", q)
  }
  colnames(Q) <- cn
  Q
}

# Per-chain matrices (samples x quantities) for a bgmycchains object. focal_tips
# and pairs are given as tip labels; they are resolved against the (shared) tree.
.chain_quantities <- function(chains, focal_tips = NULL, pairs = NULL) {
  if (!inherits(chains, "bgmycchains"))
    stop(".chain_quantities() expects a 'bgmycchains' object from bgmyc.chains().")
  runs <- chains$chains
  nchains <- length(runs)
  n <- min(vapply(runs, function(r) nrow(r$par), integer(1)))
  ref <- runs[[1]]$tree$tip.label
  if (is.null(focal_tips)) focal_tips <- ref[1]
  fi <- match(focal_tips, ref)
  if (anyNA(fi)) stop("focal_tips not found in tree tip labels.")
  pa <- pb <- integer(0); pair_names <- NULL
  if (!is.null(pairs)) {
    pairs <- as.matrix(pairs)
    if (ncol(pairs) != 2L) stop("'pairs' must have two columns (tip a, tip b).")
    pa <- match(pairs[, 1], ref); pb <- match(pairs[, 2], ref)
    if (anyNA(pa) || anyNA(pb)) stop("some pair tips not found in tree tip labels.")
    pair_names <- paste0("cspec_", pairs[, 1], "__", pairs[, 2])
  }
  out <- vector("list", nchains)
  for (k in seq_len(nchains)) {
    r <- runs[[k]]
    par <- r$par[seq_len(n), , drop = FALSE]
    p <- bgmyc.partitions(r)
    rows <- p$sample_index[seq_len(n)]
    Q <- .partition_quantities(p$partitions, fi, pa, pb)[rows, , drop = FALSE]
    cn <- colnames(Q)
    for (f in seq_along(fi)) {
      cn[cn == paste0("size_", f)]      <- paste0("size_", focal_tips[f])
      cn[cn == paste0("singleton_", f)] <- paste0("singleton_", focal_tips[f])
    }
    if (!is.null(pair_names))
      for (q in seq_along(pair_names)) cn[cn == paste0("cspec_", q)] <- pair_names[q]
    colnames(Q) <- cn
    out[[k]] <- cbind(threshold = par[, 3], logpost = par[, 4], Q)
  }
  names(out) <- paste0("chain", seq_len(nchains))
  out
}
