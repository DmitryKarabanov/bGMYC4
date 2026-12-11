## ══ 2.1g · B3 на уровне ПУЛА: устойчивость к зерну (B2_100_hap) ═════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Точность на природных данных НЕ утверждается.
## Два свежих прогона: seed 42 (конвенция слепка) и seed 7; аргументы и scale —
## из замороженного слепка. Прогон 42 заодно проверяет детерминизм под 4.4.0.
## Критерии устойчивости объявлены до прогона (см. диалог 2.1g).
## Метки: Partition/probmat/цепи — только local_*; лог и сводка — без меток.
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "bosmina")
BASE <- file.path(REPO, "benchmarks", "baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0",
          requireNamespace("aricode", quietly = TRUE))
LOG <- file.path(BD, "stepPoolSeed.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("B3-pool (зерно). Старт: ", format(Sys.time()))
say("bGMYC4 ", as.character(packageVersion("bGMYC4")))

f_hap <- file.path(BD, "trees_collapsed_800.rds")
if (!identical(unname(tools::md5sum(f_hap)), "50b6f9dd71f317da42fdcccc7785649b"))
  stop("md5 trees_collapsed_800.rds не совпал")
snap <- readRDS(file.path(BASE, "B2_100_hap.rds"))
a <- snap[["meta"]][["args"]]; sc <- snap[["meta"]][["scale"]]
IDX100 <- as.integer(round(seq(1, 800, length.out = 100)))
stopifnot(identical(as.integer(snap[["meta"]][["idx100"]]), IDX100))
trees <- readRDS(f_hap)[IDX100]
stopifnot(length(trees) == snap[["meta"]][["n_trees"]],
          setequal(trees[[1]]$tip.label, snap[["meta"]][["tip_labels"]]))
say("Деревьев ", length(trees), "; типсов ", length(trees[[1]]$tip.label),
    "; mcmc ", a$mcmc, "/", a$burnin, "/", a$thinning, "; cores ", a$cores)

ball_at <- function(vi, w, level) {
  o <- order(vi); cw <- cumsum(w[o])
  k <- which(cw >= level)[1L]; if (is.na(k)) k <- length(o)
  r <- vi[o][k]
  list(radius = r, mass = sum(w[vi <= r]), n_inside = sum(vi <= r))
}
run_pool <- function(seed) suppressMessages(bgmyc.multiphylo(trees,
                                                             mcmc = a$mcmc, burnin = a$burnin, thinning = a$thinning,
                                                             py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2, t1 = a$t1, t2 = a$t2,
                                                             scale = sc, start = a$start, cores = a$cores, seed = seed))

pool_summary <- function(res, tag) {
  th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)
  pm <- spec.probmat(res); p <- bgmyc.partitions(res)
  say(tag, ": выборок ", p[["n_samples"]], "; U = ", p[["n_unique"]])
  t0 <- Sys.time(); m <- bgmyc.median(p)
  say(tag, ": медиана за ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      " мин; кандидатов ", m[["candidates"]],
      if (m[["exact"]]) " (exact)" else " (top-K)")
  nc05 <- length(suppressWarnings(bgmyc.point(pm, ppcutoff = 0.05)))
  say(tag, ": порог mean ", round(mean(th), 3), "; median ", stats::median(th),
      "; sd ", round(stats::sd(th), 3))
  h <- hpd_discrete(th, 0.95)
  say(tag, ": HPD [", h[1], ", ", h[2], "]; линий VI-медианы ", m[["n_clusters"]],
      "; вес медианы ", format(m[["probability"]], digits = 4),
      "; ожидаемое VI ", round(m[["expected_vi"]], 4), " нат; point@0.05 ", nc05)
  bs <- lapply(c(0.50, 0.90, 0.95), function(l) ball_at(m[["vi"]], p[["weights"]], l))
  for (i in seq_along(bs)) say(tag, ": шар ", c(50, 90, 95)[i], "% — радиус ",
                               round(bs[[i]]$radius, 4), "; масса ", round(bs[[i]]$mass, 4),
                               "; разбиений внутри ", bs[[i]]$n_inside)
  list(th = th, pm = pm, p = p, m = m, balls = bs, nc05 = nc05,
       mean_t = mean(th), med_t = stats::median(th), hpd = h, sd_t = stats::sd(th))
}

say("\n══ ПРОГОН A: seed ", a$seed, " ══")
resA <- run_pool(a$seed); A <- pool_summary(resA, "A")
say("\n══ Детерминизм: A против замороженного слепка ══")
th <- A$th
new_fields <- list(par = lapply(resA, function(r) r$par),
                   threshold_table = table(th), probmat = A$pm,
                   specprobs = bgmyc.spec(resA)$specprobs, summary = summary(resA),
                   rates = suppressMessages(checkrates(resA)))
hard <- c("par", "threshold_table", "probmat", "specprobs", "rates")
ok_hard <- vapply(hard, function(f) identical(snap[[f]], new_fields[[f]]), logical(1))
for (f in hard) say(sprintf("  %-16s identical = %s", f, ok_hard[[f]]))
strip_ess <- function(s) { s$per_tree$ESS_py <- NULL; s$per_tree$ESS_pc <- NULL
s$per_tree$ESS_th <- NULL; s }
ok_sum <- identical(strip_ess(snap[["summary"]]), strip_ess(new_fields[["summary"]]))
say("  summary без ESS-колонок identical = ", ok_sum, " (ожидаю TRUE)")
ec <- c("ESS_py", "ESS_pc", "ESS_th")
say("  ESS медианы (заморозка, mcmcse): ",
    paste(round(apply(snap[["summary"]]$per_tree[, ec], 2, stats::median), 1), collapse = " / "))
say("  ESS медианы (новый, Geyer):      ",
    paste(round(apply(new_fields[["summary"]]$per_tree[, ec], 2, stats::median), 1), collapse = " / "))
det_ok <- all(ok_hard) && ok_sum
say("  ДЕТЕРМИНИЗМ: ", ifelse(det_ok, "ПОДТВЕРЖДЁН", "НАРУШЕН — разбираемся"))
if (det_ok) {
  staged <- list(meta = list(config = snap[["meta"]][["config"]], mode = snap[["meta"]][["mode"]],
                             package_version = as.character(packageVersion("bGMYC4")), args = a, scale = sc,
                             n_trees = snap[["meta"]][["n_trees"]], idx100 = snap[["meta"]][["idx100"]],
                             tip_labels = snap[["meta"]][["tip_labels"]]),
                 par = new_fields$par, threshold_table = new_fields$threshold_table,
                 probmat = new_fields$probmat, specprobs = new_fields$specprobs,
                 summary = new_fields$summary, rates = new_fields$rates)
  saveRDS(staged, file.path(BASE, "local_B2_100_hap_staged_440.rds"))
  say("  Staging-слепок для фазы 2 сохранён (local_B2_100_hap_staged_440.rds)")
}

say("\n══ ПРОГОН B: seed 7 ══")
resB <- run_pool(7L); B <- pool_summary(resB, "B")

say("\n══ СРАВНЕНИЕ A(42) vs B(7) ══")
common <- sort(intersect(rownames(A$pm), rownames(B$pm)))
d <- abs(A$pm[common, common] - B$pm[common, common])
m1 <- A$m[["partition"]][common]; m2 <- B$m[["partition"]][common]
H <- aricode::entropy(as.integer(m1), as.integer(m2))
vi_med <- 2 * H[["UV"]] - H[["U"]] - H[["V"]]
ari_med <- aricode::ARI(as.integer(m1), as.integer(m2))
i1 <- A$hpd[1]:A$hpd[2]; i2 <- B$hpd[1]:B$hpd[2]
S <- data.frame(
  d_mean_t = B$mean_t - A$mean_t, d_median_t = B$med_t - A$med_t,
  d_hpd_lo = B$hpd[1] - A$hpd[1], d_hpd_hi = B$hpd[2] - A$hpd[2],
  hpd_jaccard = length(intersect(i1, i2)) / length(union(i1, i2)),
  max_d_probmat = max(d), mean_d_probmat = mean(d),
  frac_d_gt_005 = mean(d > 0.05),
  nclust_A = A$m[["n_clusters"]], nclust_B = B$m[["n_clusters"]],
  d_nclust = B$m[["n_clusters"]] - A$m[["n_clusters"]],
  VI_medians = vi_med, ARI_medians = ari_med,
  expvi_A = A$m[["expected_vi"]], expvi_B = B$m[["expected_vi"]],
  r95_A = A$balls[[3]]$radius, r95_B = B$balls[[3]]$radius,
  d_r95 = B$balls[[3]]$radius - A$balls[[3]]$radius,
  U_A = A$p[["n_unique"]], U_B = B$p[["n_unique"]],
  point05_A = A$nc05, point05_B = B$nc05, stringsAsFactors = FALSE)
say(paste(capture.output(print(t(S), digits = 6)), collapse = "\n"))
write.csv(S, file.path(BD, "b3_poolseed.csv"), row.names = FALSE)
saveRDS(list(A = A[c("pm", "m", "balls", "hpd")], B = B[c("pm", "m", "balls", "hpd")]),
        file.path(BD, "local_b3_poolseed_objects.rds"))

crit <- c(
  "d_mean_t"      = abs(S$d_mean_t) <= 0.5,
  "hpd_lo"        = abs(S$d_hpd_lo) <= 2,
  "hpd_hi"        = abs(S$d_hpd_hi) <= 2,
  "max_d_probmat" = S$max_d_probmat <= 0.03,
  "mean_d_probmat"= S$mean_d_probmat <= 0.003,
  "d_nclust"      = abs(S$d_nclust) <= 2,
  "VI_medians"    = vi_med <= 0.15,
  "ARI_medians"   = ari_med >= 0.95,
  "d_r95"         = abs(S$d_r95) <= 0.05)
say("\n── Критерии (объявлены до прогона) ──")
for (nm in names(crit)) say(sprintf("  %-16s %s", nm, ifelse(crit[[nm]], "OK", "НЕ ВЫПОЛНЕН")))
say("РЕШЕНИЕ (устойчивость пула к зерну): ",
    ifelse(all(crit), "ПРОЙДЕНА", "НЕ ПРОЙДЕНА — разбор по флагам"))
say("Детерминизм seed42 под 4.4.0: ", ifelse(det_ok, "ПОДТВЕРЖДЁН", "НАРУШЕН"))
say("Точность на природных данных не утверждается.")
say("Готово: ", format(Sys.time()))