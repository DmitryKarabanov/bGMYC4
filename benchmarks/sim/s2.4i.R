# ══ 2.4-i · Профильный argmax на деревьях m21e ══
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
lik <- getFromNamespace("bgmyc.lik", "bGMYC4")

FIX  <- c("S20_r1","S20_r2","S40_r1","S40_r2","S60_r1","S60_r2")
GRID <- expand.grid(py = c(0, 0.5, 1, 1.5), pc = c(0, 0.5, 1, 1.5, 2))
orc  <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))
rows <- list(); profs <- list()

for (k in seq_along(FIX)) {
  fid <- FIX[k]
  ch <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", fid, ".rds"))))
  r1 <- ch[[1]]; tr <- get_tree(ch)
  dp <- bGMYC4::bgmyc.dataprep(tr); NN <- tr$Nnode; tv <- 2:NN
  truth <- truth_from_labels(tr$tip.label)
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  # страж: синтетический объект даёт ТО ЖЕ разбиение, что настоящая цепь
  stopifnot(identical(bgmyc.partitions(r1)$partitions,
                      bgmyc.partitions(mk(r1[["par"]]))$partitions))
  pa  <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  kof  <- function(t) max(prow(t))
  f1of <- function(t) pair_f1(truth[pa$tips], prow(t))
  
  L <- vapply(seq_len(nrow(GRID)), function(j)
    vapply(tv, function(t) lik(c(GRID$py[j], GRID$pc[j], t), dp), numeric(1)),
    numeric(length(tv)))
  prof <- apply(L, 1, max); jb <- apply(L, 1, which.max)
  im <- which.max(prof); t_ml <- tv[im]
  P  <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
  t_med <- as.integer(round(median(P[, 3])))
  pm <- posterior_median_f1(ch, truth)
  F1_ml <- f1of(t_ml); dL <- prof[im] - prof[match(t_med, tv)]
  Fo <- orc[[fid]][["F1_oracle"]]
  verdict <- if (Fo - F1_ml <= 0.02 && F1_ml - pm$F1_post >= 0.05)
    "L находит, апостериор теряет"
  else if (Fo - F1_ml >= 0.05 && abs(F1_ml - pm$F1_post) <= 0.02)
    "L сам не находит" else "смешанно"
  profs[[fid]] <- prof
  rows[[k]] <- data.frame(fixture = fid, t_ml = t_ml, py_ml = GRID$py[jb[im]],
                          pc_ml = GRID$pc[jb[im]], k_ml = kof(t_ml), F1_ml = F1_ml,
                          t_med = t_med, dL = dL, k_post = pm$k_post, F1_post = pm$F1_post,
                          k_oracle = orc[[fid]][["k_oracle"]], F1_oracle = Fo, verdict = verdict)
  cat(sprintf("%s: ML t=%d (py=%.2f pc=%.2f) k=%d F1=%.4f | пост k=%d F1=%.4f | оракул F1=%.4f | dL=%.1f -> %s\n",
              fid, t_ml, GRID$py[jb[im]], GRID$pc[jb[im]], kof(t_ml), F1_ml,
              pm$k_post, pm$F1_post, Fo, dL, verdict))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(SD, "s24i_profile_argmax.csv"), row.names = FALSE)
saveRDS(profs, file.path(SD, "s24i_profile_curves.rds"))
print(tab, row.names = FALSE, digits = 4)