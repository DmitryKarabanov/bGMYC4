REPO <- "C:/GEN/bGMYC4"; BM <- file.path(REPO,"benchmarks","bosmina"); BN <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
say <- function(...) { cat(...,"\n"); flush.console() }
trees <- readRDS(file.path(BM,"trees_collapsed_800.rds")); snap <- readRDS(file.path(BL <- file.path(REPO,"benchmarks","baseline"),"B2_800_hap.rds"))
cl <- parallel::makeCluster(16L)
invisible(parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL }))
parallel::clusterExport(cl, "trees", envir = environment())
mr <- parallel::parLapplyLB(cl, trees, function(tr) bgmyc.dataprep(tr)[["mrca.nodes"]])
parallel::stopCluster(cl)
res <- structure(lapply(seq_along(trees), function(q)
  structure(list(par = snap[["par"]][[q]], tree = trees[[q]], mrca = mr[[q]]), class="singlebgmyc")), class="multibgmyc")
ref <- res[[1]]$tree$tip.label
nskip <- sum(vapply(res, function(r) identical(r$tree$tip.label, ref), logical(1)))
pm_old <- function(res) {
  tr <- res[[1]]$tree; n <- length(tr$tip.label)
  pm <- matrix(0,n,n,dimnames=list(tr$tip.label,tr$tip.label))
  sv <- vapply(res, function(r) nrow(r$par), integer(1))
  for (q in seq_along(res)) {
    sq <- spec.probmat(res[[q]]); attr(sq,"class") <- NULL
    sq <- sq[tr$tip.label, tr$tip.label, drop=FALSE]
    pm <- pm + sq*sv[q]
  }
  pm <- pm/sum(sv); class(pm) <- "bgmycprobmat"; pm
}
stopifnot(identical(pm_old(res), spec.probmat(res)))   # гейт: бит-в-бит
say("деревьев в референсном порядке (skip):", nskip, "из", length(res))
tO <- numeric(5L); tN <- numeric(5L)
for (b in 1:5) {
  invisible(gc()); tO[b] <- system.time(pm_old(res))[["elapsed"]]
  invisible(gc()); tN[b] <- system.time(spec.probmat(res))[["elapsed"]]
}
say("probmat A(принудит. reorder):", paste(round(tO,2),collapse="/"), "| B(skip):", paste(round(tN,2),collapse="/"),
    "| ускорение", round(median(tO)/median(tN),2))
writeLines(c("# К1b-2 probmat reorder-skip (18.12.2026)",
             sprintf("skip-деревьев: %d/%d | identical A/B: TRUE", nskip, length(res)),
             sprintf("A с: %s (медиана %.2f) | B с: %s (медиана %.2f) | ускорение %.2fx",
                     paste(round(tO,2),collapse="/"), median(tO), paste(round(tN,2),collapse="/"), median(tN), median(tO)/median(tN))),
           file.path(BN,"perf_k1b2_probmat.md"), useBytes=TRUE)