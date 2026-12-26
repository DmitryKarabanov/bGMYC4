# CRAN/check policy: at most 2 simultaneous processes when _R_CHECK_LIMIT_CORES_
# is set (R CMD check --as-cran, CI). Locally we still exercise the wider cluster.
# Use safe_cores() in any test that requests more than 2 workers.
safe_cores <- function(n) {
  chk <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(chk) && chk != "FALSE") min(as.integer(n), 2L) else as.integer(n)
}
