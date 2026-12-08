#' Export a species partition as a CSV table
#'
#' Writes a partition (tip labels -> cluster ids) as a two-column CSV file
#' (`tip,cluster`) for downstream tools such as `delimtools`. Accepts the same
#' two input shapes as [bgmyc.expand()]: a named vector (e.g.
#' `bgmyc.median()$partition`, optionally expanded to individuals) or a list
#' of character vectors of labels (e.g. the output of [bgmyc.point()]).
#'
#' @param x A named vector (names = tip labels, values = cluster ids), or a
#'   list of character vectors of tip labels (one vector per cluster).
#' @param file Output CSV path. The parent directory is created if needed.
#' @return Invisibly, the written `data.frame` with columns `tip` (character)
#'   and `cluster` (integer).
#' @details Cluster ids are canonical integers `1..k`, numbered by first
#'   appearance in the exported row order (the convention of
#'   [bgmyc.partitions()]). For a VI-median partition exported in tip order
#'   this reproduces the median's own cluster ids. Row order is the order of
#'   `names(x)` for a vector, and cluster order then member order for a list.
#'   Labels are quoted; the file is written in UTF-8. Deterministic; no random
#'   numbers are used. SPART export is deferred on demand; a `format` argument
#'   can be added later without breaking existing calls.
#' @seealso [bgmyc.median()], [bgmyc.point()], [bgmyc.expand()]
#' @examples
#' p <- stats::setNames(c(1L, 1L, 2L), c("tipA", "tipB", "tipC"))
#' f <- tempfile(fileext = ".csv")
#' bgmyc.export(p, f)
#' utils::read.csv(f)
#' unlink(f)
#' @export
bgmyc.export <- function(x, file) {
  if (length(file) != 1L || is.na(file) || !nzchar(file))
    stop("'file' must be a single non-empty path.")
  if (is.data.frame(x))
    stop("'x' must be a named vector or a list of clusters, not a data.frame.")
  if (is.list(x)) {
    if (!all(vapply(x, is.character, logical(1))))
      stop("'x' as a list must contain character vectors of tip labels.")
    if (any(lengths(x) == 0L))
      stop("Empty clusters are not allowed.")
    tips <- unlist(x, use.names = FALSE)
    if (length(tips) == 0L) stop("'x' is empty.")
    if (anyNA(tips) || any(!nzchar(tips)))
      stop("Tip labels must not be NA or empty.")
    if (anyDuplicated(tips))
      stop("Cluster members must not repeat.")
    cluster <- rep(seq_along(x), lengths(x))
  } else {
    if (is.null(names(x)))
      stop("'x' must be a named vector or a list of clusters.")
    if (length(x) == 0L) stop("'x' is empty.")
    tips <- names(x)
    if (anyNA(tips) || any(!nzchar(tips)))
      stop("Tip labels must not be NA or empty.")
    if (anyDuplicated(tips))
      stop("Duplicated tip labels in 'x'.")
    if (anyNA(x))
      stop("NA cluster labels are not supported.")
    cx <- as.character(x)
    if (any(!nzchar(cx)))
      stop("Cluster labels must not be empty.")
    cluster <- match(cx, unique(cx))
  }
  out <- data.frame(tip = tips, cluster = as.integer(cluster),
                    stringsAsFactors = FALSE)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(out, file, row.names = FALSE, quote = TRUE,
                   fileEncoding = "UTF-8")
  invisible(out)
}
