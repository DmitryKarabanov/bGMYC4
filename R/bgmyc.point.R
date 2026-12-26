#' Point estimate of species limits from a conspecificity matrix
#'
#' Greedy single-linkage clustering: a sequence joins a cluster if its
#' probability of conspecificity with ANY member exceeds `ppcutoff`; clusters
#' with overlapping memberships are merged.
#'
#' @param probmat A `"bgmycprobmat"` matrix from [spec.probmat()].
#' @param ppcutoff Posterior probability threshold for lumping tips into
#'   species. [spec.probmat()] returns a marginal probability pooled over
#'   thresholds and trees, so it is not comparable to a clade posterior
#'   probability. Because clustering is single linkage, a species is held
#'   together by its weakest link: raising the cutoff removes bridges between
#'   intraspecific lineages and fragments real species, whereas pairs from
#'   different species usually have probabilities near zero. Empirical data
#'   typically show a stability plateau at low values (0.001 to 0.05); 0.05 is
#'   the value used in the original bGMYC documentation. Choose the cutoff from
#'   a sweep over several values and report the plateau in your methods.
#' @return A list of character vectors, each giving the members of one species.
#'   Because of phylogenetic uncertainty, not every pair within a returned
#'   species necessarily exceeds `ppcutoff`; members are connected through
#'   intermediate individuals (single linkage). A warning flags such chains.
#' @examples
#' set.seed(123)
#' data(east10)
#' res <- bgmyc.singlephy(east10[[1]], mcmc = 100, burnin = 10, thinning = 10)
#' bgmyc.point(spec.probmat(res), ppcutoff = 0.5)
#' @export
bgmyc.point <- function(probmat, ppcutoff){
  seqs <- rownames(probmat)
  n <- length(seqs)
  if (n < 2L) return(list(seqs))   # guard: single-taxon matrix
  ## Clusters are built as tip POSITIONS internally (Q6: no per-access label
  ## lookup); labels are restored once at the end, order preserved.
  pointest <- list(1L)
  nspec <- 1L
  multi <- FALSE                   # Q5: any tip joined more than one cluster
  for (i in 2:n){
    row_i <- probmat[i, ]          # Q6: extract the numeric row once per tip
    flip <- 0L
    for (j in seq_along(pointest)) {
      if (any(row_i[pointest[[j]]] > ppcutoff)){
        pointest[[j]] <- c(pointest[[j]], i)
        flip <- flip + 1L
      }
    }
    if (flip == 0L){
      nspec <- nspec + 1L
      pointest[[nspec]] <- i
    }
    if (flip > 1L) multi <- TRUE
  }
  ## Merge overlapping clusters. Q6: one unlist()/duplicated() per pass and a
  ## preallocated mask. Each pass removes >=2 clusters and appends one, so the
  ## cluster count strictly decreases and the loop terminates.
  nmerge <- 0L
  flat <- unlist(pointest)
  dup <- duplicated(flat)
  while (any(dup)){
    nmerge <- nmerge + 1L
    target <- flat[dup][1L]
    lvec <- logical(length(pointest))
    for (i in seq_along(pointest)) lvec[i] <- target %in% pointest[[i]]
    newspec <- unlist(pointest[lvec])
    newspec <- newspec[!duplicated(newspec)]
    pointest <- pointest[!lvec]
    pointest[[length(pointest) + 1L]] <- newspec
    flat <- unlist(pointest)
    dup <- duplicated(flat)
  }
  if (multi)
    warning("Not every pair within a cluster exceeds ppcutoff: single-linkage ",
            "members can be connected through intermediate individuals.",
            call. = FALSE)
  if (nmerge > 0L)
    message("Merged overlapping clusters: ", nmerge, " merge operation(s).")
  lapply(pointest, function(p) seqs[p])
}
