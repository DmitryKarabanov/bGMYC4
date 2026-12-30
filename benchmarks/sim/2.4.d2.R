SD <- "C:/GEN/bGMYC4/benchmarks/sim"
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
VI  <- getFromNamespace(".vi", "bGMYC4")
FID <- "S40_r2"

res   <- readRDS(file.path(SD, "local_s24d_chains_S40_r2.rds"))
tr    <- get_tree(unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds")))))
truth <- truth_from_labels(tr$tip.label)
ORC   <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))[[FID]]

key <- function(r) paste(r, collapse = ",")
tab <- NULL
for (nm in c("Inf", "0")) {
  idx <- if (nm == "Inf") 1:4 else 5:8        # порядок из jobs: сначала Inf, потом 0
  ch  <- structure(res[idx], class = "multibgmyc")
  p   <- bgmyc.partitions(ch); m <- bgmyc.median(p)
  med <- p$partitions[m$row, ]; tv <- truth[p$tips]
  orc <- ORC[["partition"]][p$tips]
  b   <- bgmyc.ball(p, m, 0.95)
  tab <- rbind(tab, data.frame(
    kappa = nm, k_post = max(med),
    F1_truth = pair_f1(tv, med), VI_truth = VI(tv, med),
    VI_oracle = VI(med, orc),                        # медиана -> оракул
    r95 = b$radius, median_mass = p$weights[m$row]))
}
cat("оракул: k =", max(ORC[["partition"]]),
    "; F1 к истине =", pair_f1(truth[tr$tip.label], ORC[["partition"]][tr$tip.label]),
    "; VI к истине =", VI(truth[tr$tip.label], ORC[["partition"]][tr$tip.label]), "\n")
print(tab, row.names = FALSE, digits = 4)