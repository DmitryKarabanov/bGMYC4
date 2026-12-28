## Self-paired gate: probmat / spec / partitions bit-identical on valid input.
## Arm A = before the patch, arm B = after. Fresh R session, package root.

arm <- "B"                      # for the second run change to "B"

devtools::load_all(".")
data(east10)

set.seed(42)
single <- suppressMessages(
  bgmyc.singlephy(east10[[1]], mcmc = 1000, burnin = 100, thinning = 10))
pool <- suppressMessages(
  bgmyc.multiphylo(east10, mcmc = 1000, burnin = 100, thinning = 10,
                   cores = 1, seed = 42))

out <- list(
  pm_single   = spec.probmat(single),
  pm_pool     = spec.probmat(pool),
  spec_single = bgmyc.spec(single),
  spec_pool   = bgmyc.spec(pool),
  part_single = bgmyc.partitions(single),
  part_pool   = bgmyc.partitions(pool)
)

tag <- file.path("benchmarks", "notes", paste0("threshold_drop_", arm, ".rds"))
saveRDS(out, tag)
cat("saved:", tag, "\n")

if (arm == "B") {
  a <- readRDS(file.path("benchmarks", "notes", "threshold_drop_B.rds"))
  ok <- vapply(names(out), function(nm) identical(out[[nm]], a[[nm]]), logical(1))
  print(ok)
  stopifnot(all(ok))
  cat("ALL IDENTICAL\n")
}

