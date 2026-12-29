#' Collapse a tree to one representative per haplotype
#'
#' Prunes duplicate individuals so that each haplotype is represented by a
#' single tip, as required by the GMYC model (Reid & Carstens 2012). The
#' representative of each haplotype is fixed by `map`; the 0.7 protocol uses
#' the lexicographically first label.
#'
#' @param phylo An `ape` `"phylo"` object.
#' @param map Either a named character vector (names = individual labels,
#'   values = representative labels), or a data frame with columns
#'   `haplotype_id`, `tree_label`, `is_representative` (the `haplotypes.csv`
#'   artifact), or a `"bgmyccollapse"` object. 
#'   Build one from an alignment with [bgmyc.hapmap()].
#' @return An object of class `"bgmyccollapse"`:
#'   \item{tree}{Tree containing only representatives.}
#'   \item{map}{Normalised named vector: individual -> representative.}
#'   \item{reps}{Representative labels retained.}
#'   \item{n_individuals}{Number of tips in the input tree.}
#'   \item{n_haplotypes}{Number of representatives retained.}
#'   \item{n_collapsed}{Number of duplicate tips removed.}
#' @details Rationale: correct model premises, exclusion of impossible
#'   partitions, better proposal efficiency, faster runs. The map is validated
#'   (coverage, idempotence, representatives present among tips). Collapsing
#'   uses [ape::drop.tip()] with single-node collapsing, which preserves
#'   ultrametricity and bifurcation.
#' @seealso [bgmyc.expand()], [bgmyc.hapmap()]
#' @examples
#' set.seed(1); tr <- ape::rcoal(8)
#' map <- stats::setNames(rep(tr$tip.label[1:3], length.out = 8), tr$tip.label)
#' cc <- bgmyc.collapse(tr, map)
#' cc
#' @export
bgmyc.collapse <- function(phylo, map) {
  if (!inherits(phylo, "phylo")) stop("'phylo' must be a 'phylo' object.")
  i2r <- .norm_map(map)
  labs <- phylo$tip.label
  if (!all(labs %in% names(i2r)))
    stop("'map' must cover every tip label of the tree.")
  reps <- unname(i2r[labs])
  if (!all(reps %in% labs))
    stop("Some representatives are not tree tips; prune the map or the tree first.")
  keep <- unique(reps)
  drop <- setdiff(labs, keep)
  tr <- if (length(drop)) ape::drop.tip(phylo, drop) else phylo
  out <- list(tree = tr, map = i2r, reps = keep,
              n_individuals = length(labs), n_haplotypes = length(keep),
              n_collapsed = length(drop))
  class(out) <- "bgmyccollapse"
  out
}

#' Expand a partition from haplotypes back to individuals
#'
#' Inverse of [bgmyc.collapse()]: every individual inherits the cluster of its
#' haplotype representative, so a haplotype is never split.
#'
#' @param x Either a named vector (representative -> cluster id), e.g.
#'   `bgmyc.median()$partition`, or a list of character vectors of
#'   representative labels, e.g. the output of [bgmyc.point()].
#' @param map A map as in [bgmyc.collapse()] (named vector, data frame, or
#'   a `"bgmyccollapse"` object). Build one from an alignment with [bgmyc.hapmap()].
#' @return If `x` is a named vector: a named vector over all individuals.
#'   If `x` is a list: a list of character vectors of individual labels.
#' @seealso [bgmyc.collapse()], [bgmyc.median()], [bgmyc.point()], [bgmyc.hapmap()]
#' @examples
#' set.seed(1); tr <- ape::rcoal(8)
#' map <- stats::setNames(rep(tr$tip.label[1:3], length.out = 8), tr$tip.label)
#' cc <- bgmyc.collapse(tr, map)
#' part <- stats::setNames(c(1L, 1L, 2L), cc$reps)
#' bgmyc.expand(part, cc)
#' @export
bgmyc.expand <- function(x, map) {
  i2r <- .norm_map(map)
  reps <- unique(unname(i2r))
  if (is.list(x)) {
    labs <- unlist(x, use.names = FALSE)
    if (anyDuplicated(labs)) stop("Cluster members must not repeat.")
    if (!setequal(labs, reps))
      stop("Clusters must partition exactly the representatives of 'map'.")
    return(lapply(x, function(l) names(i2r)[unname(i2r) %in% l]))
  }
  if (is.null(names(x))) stop("'x' must be a named vector or a list of clusters.")
  if (!setequal(names(x), reps))
    stop("'x' must cover exactly the representatives of 'map'.")
  out <- unname(x[unname(i2r)])
  names(out) <- names(i2r)
  out
}

#' Print a haplotype collapse
#' @param x A `"bgmyccollapse"` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.bgmyccollapse <- function(x, ...) {
  cat("Haplotype collapse (bGMYC4)\n")
  cat("  individuals: ", x$n_individuals, "\n", sep = "")
  cat("  haplotypes:  ", x$n_haplotypes, "\n", sep = "")
  cat("  collapsed:   ", x$n_collapsed, " duplicate tips\n", sep = "")
  invisible(x)
}

# Normalise and validate a map to a named character vector individual -> rep.
#' @noRd
.norm_map <- function(map) {
  if (inherits(map, "bgmyccollapse")) map <- map$map
  if (is.data.frame(map)) {
    need <- c("haplotype_id", "tree_label", "is_representative")
    if (!all(need %in% names(map)))
      stop("data.frame map must have columns: ", paste(need, collapse = ", "), ".")
    rr <- map[map$is_representative, , drop = FALSE]
    if (anyDuplicated(rr$haplotype_id))
      stop("Each haplotype must have exactly one representative.")
    if (!all(map$haplotype_id %in% rr$haplotype_id))
      stop("Some haplotypes have no representative.")
    rep_of <- stats::setNames(as.character(rr$tree_label), as.character(rr$haplotype_id))
    i2r <- stats::setNames(unname(rep_of[as.character(map$haplotype_id)]),
                           as.character(map$tree_label))
  } else {
    if (is.null(names(map))) stop("'map' must be a named character vector or a data frame.")
    i2r <- stats::setNames(as.character(unname(map)), names(map))
  }
  if (anyNA(i2r) || any(!nzchar(i2r))) stop("'map' has empty or NA representatives.")
  if (anyDuplicated(names(i2r))) stop("Duplicated individual labels in 'map'.")
  if (!all(unname(i2r) %in% names(i2r)))
    stop("Representatives must themselves be keys of 'map'.")
  if (!identical(unname(i2r[unname(i2r)]), unname(i2r)))
    stop("'map' must be idempotent: map[map[i]] == map[i].")
  i2r
}
