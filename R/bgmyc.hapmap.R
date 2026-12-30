#' Haplotype map from a sequence alignment
#'
#' Builds the individual-to-representative map used by [bgmyc.collapse()] and
#' [bgmyc.expand()] directly from an alignment: labels with identical sequences
#' share one representative.
#'
#' @param x Path to an aligned FASTA file, or a character matrix of aligned
#'   sequences (one row per sequence, `rownames` = labels).
#' @param phylo Optional `"phylo"` object or character vector of tip labels. When
#'   given, the map covers exactly these labels in this order and the alignment
#'   must contain all of them. When `NULL`, all alignment labels are used.
#' @param ignore_case Logical; compare sequences case-insensitively (default `TRUE`).
#' @return Named character vector: names are individual labels, values are the
#'   representative label of their haplotype. Ready for [bgmyc.collapse()].
#' @details Sequences are compared as literal strings. Gaps (`-`), `N` and other
#'   ambiguity codes are ordinary characters, so sequences differing only at
#'   ambiguous positions are **not** merged. This is deliberately conservative.
#'   The representative of a group is its **first** label in the requested order
#'   (tree tip order when `phylo` is supplied), making the choice deterministic
#'   and guaranteeing that representatives are tree tips.
#' @seealso [bgmyc.collapse()], [bgmyc.expand()]
#' @examples
#' fa <- tempfile(fileext = ".fasta")
#' writeLines(c(">a", "ACGT", ">b", "ACGT", ">c", "ACGA"), fa)
#' tr <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
#' m <- bgmyc.hapmap(fa, tr)
#' m
#' bgmyc.collapse(tr, m)$n_haplotypes
#' unlink(fa)
#' @export
bgmyc.hapmap <- function(x, phylo = NULL, ignore_case = TRUE) {
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) stop("FASTA file not found: ", x)
    aln <- ape::read.dna(x, format = "fasta", as.character = TRUE)
  } else if (is.matrix(x) && is.character(x)) {
    aln <- x
  } else {
    stop("'x' must be a path to an aligned FASTA file or a character matrix.")
  }
  nm <- rownames(aln)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(nm)))
    stop("The alignment must carry a non-empty label for every sequence.")
  if (anyDuplicated(nm))
    stop("Duplicate sequence labels in the alignment: ",
         paste(unique(nm[duplicated(nm)]), collapse = ", "))
  labs <- if (is.null(phylo)) nm
  else if (inherits(phylo, "phylo")) phylo$tip.label
  else as.character(phylo)
  if (!length(labs)) stop("No labels to map.")
  miss <- setdiff(labs, nm)
  if (length(miss))
    stop("The alignment does not cover ", length(miss), " of ", length(labs),
         " requested labels (e.g. ",
         paste(miss[seq_len(min(3L, length(miss)))], collapse = ", "),
         "). Prune outgroups first, or supply the alignment the trees were built from.")
  s <- vapply(seq_len(nrow(aln)), function(i) paste(aln[i, ], collapse = ""),
              character(1))
  if (ignore_case) s <- toupper(s)
  names(s) <- nm
  s <- s[labs]
  first <- !duplicated(s)
  reps <- labs[first][match(s, s[first])]
  names(reps) <- labs
  reps
}
