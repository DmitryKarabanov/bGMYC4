#' VI-median partition (point estimate)
#'
#' Point estimate of the species partition minimising the posterior expected
#' variation of information (VI). The objective for a candidate partition is
#' the weighted sum of VI distances to all unique posterior partitions
#' (weights from [bgmyc.partitions()]). For small input the exact medoid over
#' all unique partitions is computed; for large pools the candidate set is
#' restricted to the highest-weight partitions covering `cover` of the
#' posterior mass (the objective is still summed over the full posterior).
#'
#' @param p A `"bgmycpartitions"` object from [bgmyc.partitions()].
#' @param top Optional positive integer: evaluate only the `top` highest-weight
#'   partitions as candidates. `NULL` (default) uses the automatic strategy.
#' @param cover Coverage of posterior mass for the automatic top-K candidate
#'   set on large pools (default 0.99).
#' @param max_exact Pools with at most this many unique partitions use the
#'   exact medoid over all of them (default 1000).
#' @param max_candidates Upper bound on the number of candidates for large
#'   pools (default 1000), to bound computation.
#' @param cores Positive integer: number of parallel workers for candidate
#'   evaluation (default 1, sequential). Results are bit-identical to the
#'   sequential run; no random numbers are used.
#' @return An object of class `"bgmycmedian"`:
#'   \item{partition}{Named integer vector: tip labels -> canonical cluster ids.}
#'   \item{probability}{Posterior weight of the median partition.}
#'   \item{expected_vi}{Posterior expected VI of the median (nats).}
#'   \item{vi}{Numeric vector: VI from the median to every unique partition
#'     (input for the credible ball).}
#'   \item{row}{Row index of the median in `p$partitions`.}
#'   \item{n_clusters}{Number of clusters in the median.}
#'   \item{n_unique}{Number of unique partitions.}
#'   \item{candidates}{Number of candidates evaluated.}
#'   \item{exact}{TRUE if all unique partitions were evaluated.}
#'   \item{tips}{Tip labels.}
#' @details Deterministic; no random numbers. Partition entropies are
#'   precomputed once; joint counts use guarded `tabulate()` (see internal
#'   `.vi_joint`). The credible-ball radius is derived from `$vi` in a later
#'   step. The top-K restriction bounds cost on large pools.
#' @seealso [bgmyc.partitions()], [bgmyc.point()]
#' @examples
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10, thinning = 10)
#' p <- bgmyc.partitions(res)
#' m <- bgmyc.median(p)
#' m
#' @export
bgmyc.median <- function(p, top = NULL, cover = 0.99,
                         max_exact = 1000L, max_candidates = 1000L, cores = 1L) {
  if (!inherits(p, "bgmycpartitions"))
    stop("bgmyc.median() expects a 'bgmycpartitions' object (see bgmyc.partitions()).")
  if (cover <= 0 || cover > 1) stop("'cover' must be in (0, 1].")
  cores <- as.integer(cores)[1L]
  if (is.na(cores) || cores < 1L) stop("'cores' must be a positive integer.")
  P <- p$partitions
  w <- p$weights
  U <- nrow(P)
  if (U < 1L) stop("No partitions to summarise.")
  
  if (!is.null(top)) {
    top <- as.integer(top)
    if (top < 1L) stop("'top' must be a positive integer.")
    K <- min(top, U)
    cand <- order(w, decreasing = TRUE)[seq_len(K)]
  } else if (U <= max_exact) {
    cand <- seq_len(U)
  } else {
    o <- order(w, decreasing = TRUE)
    cw <- cumsum(w[o])
    K <- which(cw >= cover)[1L]
    if (is.na(K)) K <- U
    K <- min(K, max_candidates, U)
    cand <- o[seq_len(K)]
  }
  cand <- sort(cand)
  
  H <- vapply(seq_len(U), function(u) .vi_entropy(P[u, ]), numeric(1))
  
  ## Private work env: parent = namespace, so serialising the worker closure
  ## never touches the median frame (which holds the cluster object itself).
  if (length(cand) == U) {
    ## Exact mode: every row is a candidate. VI is symmetric, so the upper
    ## triangle (diagonal included) is computed once and mirrored: U(U+1)/2
    ## joint calls instead of U^2. Copied entries carry ~1e-16 (tabulate order
    ## differs between .vi_joint(a,b) and .vi_joint(b,a)); gate: partition/row
    ## identical, expected_vi/vi within 1e-12. Memory U^2*8 = 8 MB at the
    ## default max_exact = 1000.
    work <- new.env(parent = environment(.vi_joint))
    work$P <- P; work$H <- H; work$U <- U
    work$row <- function(i) {
      pi <- P[i, ]; Hi <- H[i]
      vapply(i:U, function(j)
        max(0, 2 * .vi_joint(pi, P[j, ]) - Hi - H[j]), numeric(1))
    }
    if (cores > 1L && U > 1L) {
      cl <- parallel::makeCluster(min(cores, U))
      on.exit(parallel::stopCluster(cl), add = TRUE)
      invisible(parallel::clusterEvalQ(cl, { library(bGMYC4); NULL }))
      parallel::clusterExport(cl, "row", envir = work)
      rows <- parallel::parLapplyLB(cl, seq_len(U), work$row)
    } else {
      rows <- lapply(seq_len(U), work$row)
    }
    V <- matrix(0, U, U)
    for (i in seq_len(U)) V[i, i:U] <- rows[[i]]
    for (i in seq_len(U)[-1L]) V[i, seq_len(i - 1L)] <- V[seq_len(i - 1L), i]
    ## same summation order as the per-candidate objective: sum(w * row)
    f <- vapply(seq_len(U), function(i) sum(w * V[i, ]), numeric(1))
  } else {
    ## Top-K / explicit top: unchanged streaming path. The sum over all U rows
    ## is unavoidable; only candidate-candidate pairs would be redundant (~3%
    ## at K=1000/U=18110), not worth a K x U matrix. Keeps pooled answers
    ## bit-identical.
    work <- new.env(parent = environment(.vi_joint))
    work$P <- P; work$w <- w; work$H <- H; work$U <- U
    work$obj <- function(i) {
      pi <- P[i, ]; Hi <- H[i]
      sum(w * vapply(seq_len(U), function(j)
        max(0, 2 * .vi_joint(pi, P[j, ]) - Hi - H[j]), numeric(1)))
    }
    if (cores > 1L && length(cand) > 1L) {
      cl <- parallel::makeCluster(min(cores, length(cand)))
      on.exit(parallel::stopCluster(cl), add = TRUE)
      invisible(parallel::clusterEvalQ(cl, { library(bGMYC4); NULL }))
      parallel::clusterExport(cl, "obj", envir = work)
      f <- unlist(parallel::parLapplyLB(cl, cand, work$obj), use.names = FALSE)
    } else {
      f <- vapply(cand, work$obj, numeric(1))
    }
  }
  
  fmin <- min(f)
  ties <- cand[abs(f - fmin) <= 1e-12]
  best <- ties[order(-w[ties], ties)][1L]
  
  if (length(cand) == U) {
    vi_best <- V[best, ]                 # reuse the median row (exact mode)
  } else {
    vi_best <- vapply(seq_len(U), function(j)
      max(0, 2 * .vi_joint(P[best, ], P[j, ]) - H[best] - H[j]), numeric(1))
  }
  part <- P[best, ]
  names(part) <- p$tips
  out <- list(partition = part, probability = w[best],
              expected_vi = sum(w * vi_best), vi = vi_best, row = best,
              n_clusters = max(part), n_unique = U, candidates = length(cand),
              exact = length(cand) == U, tips = p$tips)
  class(out) <- "bgmycmedian"
  out
}

#' Print a VI-median partition
#'
#' @param x A `"bgmycmedian"` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.bgmycmedian <- function(x, ...) {
  cat("VI-median partition (bGMYC4)\n")
  cat("  tips:             ", length(x$tips), "\n", sep = "")
  cat("  clusters:         ", x$n_clusters, "\n", sep = "")
  cat("  posterior prob:   ", format(x$probability, digits = 4), "\n", sep = "")
  cat("  expected VI:      ", format(x$expected_vi, digits = 4), " nats\n", sep = "")
  cat("  unique partitions: ", x$n_unique, "; candidates: ", x$candidates,
      if (x$exact) " (exact)" else " (top-K approximation)", "\n", sep = "")
  invisible(x)
}
