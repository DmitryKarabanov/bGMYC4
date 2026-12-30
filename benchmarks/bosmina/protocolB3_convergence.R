## ══ 2.1f · Протокол B, проверка B3: устойчивость к зерну и деревьям ══════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Точность на природных данных НЕ утверждается.
## Объявлено до прогона:
##   Деревья (220 гаплотипов): MCC-220 + trees_collapsed_800[IDX100[c(1,50)]].
##   Зёрна: 42 (конвенция слепка) и 7. Итого 3 дерева × 2 зерна = 6 прогонов.
##   Цепи: bgmyc.chains, 4 × 50000/5000/50, dispersed, py[0,1.5], pc[0,2],
##         t[2,Nnode], scale hap220, cores 4, likelihood по умолчанию.
##   Ворота (на каждый прогон): R̂ < 1.01 и ESS_bulk >= 400 для всех конечных
##         величин; ESS_tail >= 400 только для py/pc/logpost; хвост порога и
##         дискретных признаков — справочно. Жёсткие флаги: NA по py/pc/t/logpost,
##         sd(t)=0. Константные признаки исключаются со счётчиком.
##   Фокальные типсы: 5 фиксированных лексикографических позиций (одинаковы во
##         всех прогонах), в логе — F1..F5 без меток.
##   Пары: 200 на прогон, окно [0.5*tau, 2*tau] вокруг медианного порога, seed 42.
##   Устойчивость: |Δ mean t|, |Δ median t|, перекрытие 95% HPD, max/mean |Δ probmat|,
##         ARI и сырая VI (наты) между МОДАЛЬНЫМИ разбиениями пулов.
##         Зерно-пары: ожидаем плотное согласие. Дерево-пары: расхождения —
##         филогенетическая неопределённость, НЕ провал (ворот на них нет).
##   Метки: цепи и таблица величин — только в local_*; лог и сводка — без меток.
## ════════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
LOG <- file.path(BD, "stepB3.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("B3. Старт: ", format(Sys.time()))
say("bGMYC4 ", as.character(packageVersion("bGMYC4")), "; ape ", as.character(packageVersion("ape")))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
stopifnot(requireNamespace("aricode", quietly = TRUE))

MD5 <- c(trees_collapsed_800.rds = "50b6f9dd71f317da42fdcccc7785649b",
         mcc_collapsed.rds       = "127c990321a98465fce25e872c08a87b")
chk <- function(f, key) { m <- unname(tools::md5sum(f))
if (!identical(m, MD5[[key]])) stop("md5 не совпал: ", f) }
f_hap <- file.path(BD, "trees_collapsed_800.rds"); chk(f_hap, "trees_collapsed_800.rds")
f_mcc <- file.path(BD, "mcc_collapsed.rds");       chk(f_mcc, "mcc_collapsed.rds")
hap800 <- readRDS(f_hap); mcc <- readRDS(f_mcc)
IDX100 <- as.integer(round(seq(1, 800, length.out = 100)))
TREES <- list(MCC220 = mcc, T_idx1 = hap800[[IDX100[1]]], T_idx50 = hap800[[IDX100[50]]])
say("Деревья: MCC220, T_idx1 (индекс ", IDX100[1], "), T_idx50 (индекс ", IDX100[50], ")")
SC <- c(3.1250226828681691, 6.5613566085664425, 13.780461556085907)

cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  all(c(".ess_basic", ".rhat", ".chain_quantities", ".threshold_clusters",
        ".tip_descendants") %in% ls(asNamespace("bGMYC4"), all.names = TRUE)) })
parallel::stopCluster(cl0); stopifnot(isTRUE(okw[[1]]))
say("Проверка воркера: OK")

tau_hat <- function(tr, r1, t_med) {
  n <- ape::Ntip(tr); desc <- bGMYC4:::.tip_descendants(tr)
  cid <- bGMYC4:::.threshold_clusters(r1, t_med, desc, n)
  bt <- ape::branching.times(tr); cl <- split(seq_len(n), cid)
  h <- vapply(cl, function(tt) { if (length(tt) < 2L) return(0)
    unname(bt[as.character(ape::getMRCA(tr, tt))]) }, numeric(1))
  stats::median(h[h > 0])
}
pick_pairs <- function(tr, tau, n_pairs = 200L, seed = 42L) {
  n <- ape::Ntip(tr)
  d <- ape::node.depth.edgelength(tr); ht <- max(d[seq_len(n)]) - d
  kids <- split(tr$edge[, 2L], tr$edge[, 1L]); node_ids <- (n + 1L):(n + tr$Nnode)
  nchild <- vapply(node_ids, function(v) length(kids[[as.character(v)]]), integer(1))
  desc <- bGMYC4:::.tip_descendants(tr)
  pick <- function(ch) { if (ch <= n) return(ch); dd <- desc[[ch - n]]
  if (length(dd) == 1L) return(dd); sample(dd, 1L) }
  inwin <- which(ht[node_ids] >= 0.5 * tau & ht[node_ids] <= 2 * tau & nchild >= 2L)
  set.seed(seed)
  used <- if (length(inwin) > n_pairs) sample(inwin, n_pairs) else inwin
  if (!length(used)) return(matrix(integer(0), ncol = 2L))
  k_per <- max(1L, as.integer(ceiling(n_pairs / length(used))))
  do.call(rbind, lapply(used, function(v) {
    kk <- kids[[as.character(n + v)]]
    do.call(rbind, lapply(seq_len(k_per), function(z) {
      two <- if (length(kk) > 2L) sample(kk, 2L) else kk[1:2]
      c(pick(two[1L]), pick(two[2L])) })) }))
}
vi_nats <- function(a, b) { H <- aricode::entropy(as.integer(a), as.integer(b))
2 * H[["UV"]] - H[["U"]] - H[["V"]] }

hard_q <- c("py", "pc", "threshold", "logpost"); tail_q <- c("py", "pc", "logpost")
rows <- list(); k <- 0L; runs <- list(); t_start <- Sys.time()
for (tn in names(TREES)) for (sd in c(42L, 7L)) {
  tag <- paste0(tn, "_seed", sd); tr <- TREES[[tn]]
  say("\n══ ", tag, " ══")
  labs <- sort(tr$tip.label)
  focal <- labs[c(1L, 56L, 111L, 166L, length(labs))]
  ch <- suppressMessages(bgmyc.chains(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                                      py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL, scale = SC, start = NULL,
                                      nchains = 4L, seed = sd, cores = 4L, dispersed = TRUE))
  saveRDS(ch, file.path(BD, paste0("local_b3_chains_", tag, ".rds")))
  pl <- bgmyc.pool(ch)
  t_pool <- pl$par[, 3]; t_med <- as.integer(round(stats::median(t_pool)))
  tau <- tau_hat(tr, ch$chains[[1]], t_med)
  pr_ij <- pick_pairs(tr, tau)
  pr_lab <- if (nrow(pr_ij)) cbind(tr$tip.label[pr_ij[, 1]], tr$tip.label[pr_ij[, 2]]) else NULL
  conv <- bgmyc.convergence(ch, focal_tips = focal, pairs = pr_lab)
  sm <- conv[["summary"]]
  say("accept py/pc/t (медиана по цепям): ",
      paste(sprintf("%.3f", apply(conv[["per_chain_accept"]], 2, stats::median)), collapse = "/"),
      "; t_med ", t_med, "; tau ", round(tau, 4), "; sd(t) ", round(stats::sd(t_pool), 3),
      "; пар ", nrow(pr_ij))
  for (qi in seq_len(nrow(sm))) {
    qn <- sm[["parameter"]][qi]; hard <- qn %in% hard_q
    const <- is.na(sm[["Rhat"]][qi]) && is.na(sm[["ESS_bulk"]][qi])
    k <- k + 1L
    rows[[k]] <- data.frame(run = tag, tree = tn, seed = sd, quantity = qn,
                            hard = hard, constant = const,
                            Rhat = sm[["Rhat"]][qi], ESS_bulk = sm[["ESS_bulk"]][qi], ESS_tail = sm[["ESS_tail"]][qi],
                            gate_rhat = if (const) (if (hard) FALSE else NA) else isTRUE(sm[["Rhat"]][qi] < 1.01),
                            gate_bulk = if (const) (if (hard) FALSE else NA) else isTRUE(sm[["ESS_bulk"]][qi] >= 400),
                            gate_tail = if (const || !(qn %in% tail_q)) NA else isTRUE(sm[["ESS_tail"]][qi] >= 400),
                            stringsAsFactors = FALSE)
  }
  for (qn in hard_q) { z <- sm[sm[["parameter"]] == qn, ]
  say(sprintf("  %-10s Rhat %.4f | bulk %.0f | tail %s", qn, z[["Rhat"]], z[["ESS_bulk"]],
              ifelse(is.na(z[["ESS_tail"]]), "NA", sprintf("%.0f", z[["ESS_tail"]])))) }
  pp <- sm[grepl("^cspec_", sm[["parameter"]]), ]
  inf <- pp[!is.na(pp[["Rhat"]]), ]
  say("  пары: всего ", nrow(pp), "; информативных ", nrow(inf), "; константных ", nrow(pp) - nrow(inf))
  if (nrow(inf)) say(sprintf("  пары инф.: Rhat макс %.4f | bulk мин %.0f",
                             max(inf[["Rhat"]]), min(inf[["ESS_bulk"]])))
  ff <- sm[grepl("^(size_|singleton_)", sm[["parameter"]]), ]
  fi <- ff[!is.na(ff[["Rhat"]]), ]
  say("  фокальные F1..F5: информативных ", nrow(fi), " из ", nrow(ff),
      if (nrow(fi)) sprintf("; Rhat макс %.4f; bulk мин %.0f", max(fi[["Rhat"]]), min(fi[["ESS_bulk"]])) else "")
  pm <- spec.probmat(pl); p <- bgmyc.partitions(pl)
  modal <- p[["partitions"]][which.max(p[["weights"]]), ]
  runs[[tag]] <- list(tree = tn, seed = sd, t_mean = mean(t_pool), t_med = stats::median(t_pool),
                      hpd = hpd_discrete(t_pool, 0.95), pm = pm, modal = modal, U = p[["n_unique"]],
                      nclust = length(unique(modal)))
  say("  порог: mean ", round(mean(t_pool), 2), "; HPD [",
      runs[[tag]][["hpd"]][1], ", ", runs[[tag]][["hpd"]][2], "]; модальных кластеров ",
      runs[[tag]][["nclust"]], "; U ", p[["n_unique"]])
  if (tn == "MCC220" && sd == 42L && requireNamespace("posterior", quietly = TRUE)) {
    n_min <- min(vapply(ch$chains, function(r) nrow(r$par), integer(1)))
    X <- do.call(cbind, lapply(ch$chains, function(r) r$par[seq_len(n_min), 3]))
    say("  spot-check posterior: Δrhat ", format(abs(conv$rhat[["threshold"]] - posterior::rhat(X)), digits = 3),
        ", Δess_bulk ", format(abs(conv$ess_bulk[["threshold"]] - posterior::ess_bulk(X)), digits = 3))
  }
}
D <- do.call(rbind, rows)
write.csv(D, file.path(BD, "local_b3_convergence.csv"), row.names = FALSE)  # содержит метки

cmp <- function(a, b) {
  r1 <- runs[[a]]; r2 <- runs[[b]]
  common <- sort(intersect(rownames(r1$pm), rownames(r2$pm)))
  d <- abs(r1$pm[common, common] - r2$pm[common, common])
  m1 <- r1$modal[common]; m2 <- r2$modal[common]
  i1 <- r1$hpd[1]:r1$hpd[2]; i2 <- r2$hpd[1]:r2$hpd[2]
  data.frame(run_a = a, run_b = b,
             d_mean_t = r1$t_mean - r2$t_mean, d_median_t = r1$t_med - r2$t_med,
             hpd_jaccard = length(intersect(i1, i2)) / length(union(i1, i2)),
             max_d_probmat = max(d), mean_d_probmat = mean(d),
             ARI = aricode::ARI(as.integer(m1), as.integer(m2)), VI_nats = vi_nats(m1, m2),
             stringsAsFactors = FALSE)
}
say("\n── Устойчивость к ЗЕРНУ (одно дерево, 42 vs 7) ──")
S1 <- do.call(rbind, lapply(names(TREES), function(tn) cmp(paste0(tn, "_seed42"), paste0(tn, "_seed7"))))
say(paste(capture.output(print(S1, row.names = FALSE, digits = 4)), collapse = "\n"))
say("\n── Различия между ДЕРЕВЬЯМИ (филогенетическая неопределённость, не ворота) ──")
S2 <- do.call(rbind, lapply(c(42L, 7L), function(sd) {
  do.call(rbind, lapply(list(c("MCC220","T_idx1"), c("MCC220","T_idx50"), c("T_idx1","T_idx50")),
                        function(pr) cmp(paste0(pr[1], "_seed", sd), paste0(pr[2], "_seed", sd)))) }))
say(paste(capture.output(print(S2, row.names = FALSE, digits = 4)), collapse = "\n"))
write.csv(rbind(data.frame(kind = "seed", S1), data.frame(kind = "tree", S2)),
          file.path(BD, "b3_stability.csv"), row.names = FALSE)   # без меток

say("\n══ ИТОГ B3 ══")
all_ok <- TRUE
for (tag in unique(D[["run"]])) {
  d <- D[D[["run"]] == tag, ]
  fails <- d[(!is.na(d[["gate_rhat"]]) & !d[["gate_rhat"]]) |
               (!is.na(d[["gate_bulk"]]) & !d[["gate_bulk"]]) |
               (!is.na(d[["gate_tail"]]) & !d[["gate_tail"]]), ]
  hn <- d[d[["hard"]] & (is.na(d[["Rhat"]]) | is.na(d[["ESS_bulk"]])), ]
  ok <- nrow(fails) == 0 && nrow(hn) == 0; all_ok <- all_ok && ok
  say(tag, ": провалов ", nrow(fails), "; жёстких флагов ", nrow(hn), " -> ",
      ifelse(ok, "ПРОХОДИТ", "НЕ ПРОХОДИТ"))
  if (nrow(fails)) for (i in seq_len(min(8, nrow(fails))))
    say("   провал (индекс строки в local CSV) ", which(D[["run"]] == tag)[as.integer(rownames(fails))[i]] -
          min(which(D[["run"]] == tag)) + 1L, ": R=", format(fails[["Rhat"]][i]),
        " bulk=", format(fails[["ESS_bulk"]][i]))
}
say("РЕШЕНИЕ B3 (ворота сходимости): ", ifelse(all_ok, "ПРОЙДЕНЫ", "НЕ ПРОЙДЕНЫ"))
say("Устойчивость к зерну — см. таблицу; расхождения между деревьями — свойство набора.")
say("Точность на природных данных не утверждается: истинное разбиение неизвестно.")
say("Время: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " мин")
say("Готово: ", format(Sys.time()))