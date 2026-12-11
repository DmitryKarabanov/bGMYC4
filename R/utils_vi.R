# Variation of information (VI) between two partitions, in nats.
# Internal: used by partition-level summaries (VI median, credible ball).
# Pure base R; cross-checked against aricode in tests (tolerance 1e-10).
# VI = 2 * H_joint - H_A - H_B = H(A|B) + H(B|A).
#' @noRd
.vi <- function(a, b) {
  if (length(a) != length(b))
    stop("'a' and 'b' must have the same length.")
  n <- length(a)
  if (n == 0L)
    stop("'a' and 'b' must have positive length.")
  if (anyNA(a) || anyNA(b))
    stop("NA labels are not supported.")
  tb <- table(a, b)
  ent <- function(cnt) {
    cnt <- as.numeric(cnt[cnt > 0])
    -sum(cnt * log(cnt)) / n + log(n)   # nats; mirrors aricode::entropy arithmetic
  }
  Hjoint <- ent(tb)
  Ha <- ent(rowSums(tb))
  Hb <- ent(colSums(tb))
  max(0, 2 * Hjoint - Ha - Hb)
}
