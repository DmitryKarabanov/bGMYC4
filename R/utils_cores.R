## Shared validation of the `cores` argument (bgmyc.multiphylo, bgmyc.chains,
## bgmyc.median). Semantics are exactly those bgmyc.median has always used:
## coerce to a single integer, reject NA and values below 1. Non-integers are
## truncated and only the first element is used, as before.
##
## Before this helper the two wrappers did not validate at all: cores = 0 or a
## negative value silently ran sequentially (the branch is `cores <= 1L`), while
## NA / NULL / character / vector inputs failed with obscure errors from `if`
## or `min`. Valid values (>= 1) are unaffected: the sequential and parallel
## paths are chosen exactly as before.
##
## The CRAN/check limit of 2 processes is enforced by parallel itself
## (.check_ncores); tests use safe_cores(). This helper does not cap cores.

#' @noRd
.validate_cores <- function(cores) {
  cores <- as.integer(cores)[1L]
  if (is.na(cores) || cores < 1L) stop("'cores' must be a positive integer.")
  cores
}
