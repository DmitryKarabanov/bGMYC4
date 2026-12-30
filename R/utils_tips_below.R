# Internal helpers for fast post-processing (spec.probmat, bgmyc.spec).
# The species clustering is a deterministic function of (tree, threshold):
# tip descendants are computed once per tree, then clusters are built
# once per unique threshold and weighted by its frequency.

#' @noRd
.tip_descendants <- function(tr) {
  numtip <- length(tr$tip.label)
  nnode  <- tr$Nnode
  child  <- split(tr$edge[, 2], tr$edge[, 1])
  desc   <- vector("list", nnode)
  get_desc <- function(v) {
    if (!is.null(desc[[v]])) return(desc[[v]])
    cd <- child[[as.character(numtip + v)]]
    if (is.null(cd)) cd <- integer(0)
    res <- c(cd[cd <= numtip],
             unlist(lapply(cd[cd > numtip] - numtip, get_desc)))
    desc[[v]] <<- res
    res
  }
  for (v in seq_len(nnode)) get_desc(v)
  desc
}

#' @noRd
.threshold_clusters <- function(single, t, desc, numtip) {
  mrc <- single$mrca[[t]]
  cid <- integer(numtip)
  for (i in seq_along(mrc)) cid[desc[[mrc[i]]]] <- i
  singles <- which(cid == 0L)
  if (length(singles)) cid[singles] <- seq_along(singles) + length(mrc)
  cid
}

#' @noRd
.require_mrca <- function(res, fn) {
  if (inherits(res, "singlebgmyc")) {
    bad <- if (is.null(res$mrca) || length(res$mrca) == 0L) TRUE else FALSE
  } else if (inherits(res, "multibgmyc")) {
    bad <- any(vapply(res, function(r)
      is.null(r$mrca) || length(r$mrca) == 0L, logical(1)))
  } else {
    return(invisible(NULL))   # class check happens downstream
  }
  if (bad)
    stop(fn, ": incomplete result object - the `mrca` field is missing. ",
         "Without the per-threshold MRCA tables every sample would silently ",
         "collapse to the degenerate partition in which every tip is its own ",
         "lineage. This happens when a `singlebgmyc` is saved with only ",
         "`tree` and `par` (e.g. a frozen fixture). Restore the field with ",
         "`res$mrca <- bgmyc.dataprep(res$tree)$mrca.nodes`, or re-run the sampler.",
         call. = FALSE)
}
