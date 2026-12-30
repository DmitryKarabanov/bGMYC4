# ══ 2.3a · Оракульный провенанс: фикстуры против апостериора ══
# Для каждой фикстуры: F1_oracle, k_oracle, thr, n_tied  против  F1_post, k_post.
# БЕЗ MCMC: цепи уже в sim/m22d, sim/m22e. Запускать в ЧИСТОЙ сессии (RNGkind).

REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))

# Пороги декомпозиции, объявлены ДО прогона (ждут твоего подтверждения):
SATURATED_GAP  <- 0.02   # gap <= 0.02 -> фикстура насыщена, не дефект
IMPROVABLE_GAP <- 0.05   # gap >= 0.05 -> есть запас, адрес 2.4

oracle_store <- list()

# ── 1. Демо-регрессионный гейт: воспроизвести якоря из sim_check.csv ──
demo_expected <- data.frame(
  S          = c(20L, 40L, 60L),
  F1         = c(0.999792531120332, 0.913511329832164, 0.983105068479456),
  k          = c(19L, 81L, 62L),
  thr_hclust = c(0.683082200000001, 0.100464730000001, 0.242507660000001),
  n_tied     = c(1L, 1L, 1L))
demo_rows <- list()
for (i in seq_len(nrow(demo_expected))) {
  S <- demo_expected$S[i]; s <- sim_s1a(S, seed = S)
  orc <- oracle_f1_provenance(s$tree, s$truth); e <- demo_expected[i, ]
  ok <- isTRUE(all.equal(orc$F1, e$F1, tolerance = 1e-12)) && orc$k == e$k &&
    orc$n_tied == e$n_tied && isTRUE(all.equal(orc$cut_hclust, e$thr_hclust, tolerance = 1e-12))
  if (!ok) stop(sprintf("Регрессия оракула на демо S=%d", S))
  fid <- sprintf("demo_S%02d", S)
  oracle_store[[fid]] <- list(S_true = S, F1_oracle = orc$F1, cut_hclust = orc$cut_hclust,
                              cut_age = orc$cut_age, k_oracle = orc$k, n_tied = orc$n_tied,
                              partition = orc$partition, truth = s$truth)
  demo_rows[[i]] <- data.frame(fixture = fid, S_true = S, k_oracle = orc$k, F1_oracle = orc$F1,
                               thr_age = orc$cut_age, n_tied = orc$n_tied)
  cat(sprintf("  demo S=%2d: F1=%.6f k=%d thr_age=%.7f  OK\n", S, orc$F1, orc$k, orc$cut_age))
}

# ── 2. Kingman: оракул + база 50k (m21e) ──────────────────────────────
kingman <- data.frame(
  fixture = c("S20_r1","S20_r2","S40_r1","S40_r2","S60_r1","S60_r2"),
  S_true  = c(20L,20L,40L,40L,60L,60L),
  F1_pub  = c(0.7041, 0.9793, 0.9983, 0.6109, 0.8992, 0.9927),
  stringsAsFactors = FALSE)
kingman$tree_file <- paste0("m22d/", kingman$fixture, "_py1.2_pc1.5.rds")
kingman$post_file <- paste0("m21e/chains_", kingman$fixture, ".rds")

tune    <- read.csv(file.path(SD, "tune_s1a.csv"))
tune_or <- setNames(tune$oracle_F1, c("S20_r1","S40_r1","S60_r1"))

king_rows <- list()
for (i in seq_len(nrow(kingman))) {
  fid <- kingman$fixture[i]
  tr  <- get_tree(unwrap_chains(readRDS(file.path(SD, kingman$tree_file[i]))))
  chb <- unwrap_chains(readRDS(file.path(SD, kingman$post_file[i])))
  d <- tree_diff(tr, get_tree(chb))
  if (!(d$tips && d$edge && isTRUE(d$max_dlen == 0)))
    stop(sprintf("%s: дерево в m22d и m21e РАЗНОЕ (max|dlen|=%s)", fid, d$max_dlen))
  truth <- truth_from_labels(tr$tip.label)
  stopifnot(length(unique(truth)) == kingman$S_true[i])
  orc <- oracle_f1_provenance(tr, truth)
  pm  <- posterior_median_f1(chb, truth)
  gap <- orc$F1 - kingman$F1_pub[i]
  verdict <- if (gap <= SATURATED_GAP) "насыщена"
  else if (gap >= IMPROVABLE_GAP) "есть запас (2.4)"
  else "серая зона"
  dOr <- if (fid %in% names(tune_or)) orc$F1 - tune_or[[fid]] else NA_real_
  oracle_store[[fid]] <- list(S_true = kingman$S_true[i], F1_oracle = orc$F1,
                              cut_hclust = orc$cut_hclust, cut_age = orc$cut_age, k_oracle = orc$k,
                              n_tied = orc$n_tied, partition = orc$partition, truth = truth)
  king_rows[[i]] <- data.frame(fixture = fid, S_true = kingman$S_true[i],
                               k_oracle = orc$k, F1_oracle = orc$F1, thr_age = orc$cut_age, n_tied = orc$n_tied,
                               dOracle_tune = dOr, k_post = pm$k_post, F1_post = pm$F1_post,
                               dF1_pub = pm$F1_post - kingman$F1_pub[i], gap = gap, verdict = verdict,
                               median_mass = pm$median_mass, stringsAsFactors = FALSE)
  cat(sprintf("  %s: oracle F1=%.4f k=%2d | post F1=%.4f k=%2d | gap=%.4f -> %s\n",
              fid, orc$F1, orc$k, pm$F1_post, pm$k_post, gap, verdict))
}

# ── 3. Итог: таблица + RDS ────────────────────────────────────────────
rbind_fill <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  cn <- unique(unlist(lapply(dfs, names)))
  dfs <- lapply(dfs, function(d) {
    for (nm in setdiff(cn, names(d))) d[[nm]] <- NA
    d[, cn, drop = FALSE]
  })
  do.call(rbind, dfs)
}
tab <- rbind_fill(c(demo_rows, king_rows))
write.csv(tab, file.path(SD, "s23_oracle_provenance.csv"), row.names = FALSE)
saveRDS(oracle_store, file.path(SD, "s23_oracle_partitions.rds"))
print(tab, row.names = FALSE, digits = 4)
