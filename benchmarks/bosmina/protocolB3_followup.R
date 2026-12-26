## ══ 2.1f follow-up · B3: пилот масштаба + подтверждающий прогон ════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Ворота прежние: R̂ < 1.01; ESS_bulk >= 400 (пул);
## ESS_tail >= 400 только для py/pc/logpost; хвост порога/дискретных — справочно.
## Диагнозы (stepB3diag): застрявших цепей нет; провалы маргинальные, в парах.
## Пилот: T_idx1 seed42, 50k: V0 (из B3), VA = scale[1]*0.5, VB = VA+scale[3]*1.5.
## Правило подтверждения: победитель пилота -> 6 прогонов 50k с его scale;
##                        нет победителя -> 6 прогонов 200k с V0.
## Метки — только в local_*; публичный лог без меток.
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0",
          requireNamespace("aricode", quietly = TRUE))
LOG <- file.path(BD, "stepB3f.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("B3 follow-up. Старт: ", format(Sys.time()))

MD5 <- c(trees_collapsed_800.rds = "50b6f9dd71f317da42fdcccc7785649b",
         mcc_collapsed.rds       = "127c990321a98465fce25e872c08a87b")
chk <- function(f, key) { m <- unname(tools::md5sum(f))
if (!identical(m, MD5[[key]])) stop("md5 не совпал: ", f) }
f_hap <- file.path(BD, "trees_collapsed_800.rds"); chk(f_hap, "trees_collapsed_800.rds")
f_mcc <- file.path(BD, "mcc_collapsed.rds");       chk(f_mcc, "mcc_collapsed.rds")
hap800 <- readRDS(f_hap); mcc <- readRDS(f_mcc)
IDX100 <- as.integer(round(seq(1, 800, length.out = 100)))
TREES <- list(MCC220 = mcc, T_idx1 = hap800[[IDX100[1]]], T_idx50 = hap800[[IDX100[50]]])

SC0 <- c(3.1250226828681691, 6.5613566085664425, 13.780461556085907)
SCA <- SC0; SCA[1] <- SC0[1] * 0.5
SCB <- SCA; SCB[3] <- SC0[3] * 1.5
say("Варианты: V0 = базовый; VA = scale[1] x 0.5; VB = VA + scale[3] x 1.5")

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

# Полный анализ готовых цепей (без MCMC): ворота + объекты устойчивости.
analyze <- function(ch, tr, tag) {
  labs <- sort(tr$tip.label)
  focal <- labs[c(1L, 56L, 111L, 166L, length(labs))]
  pl <- bgmyc.pool(ch)
  t_pool <- pl$par[, 3]; t_med <- as.integer(round(stats::median(t_pool)))
  tau <- tau_hat(tr, ch$chains[[1]], t_med)
  pr_ij <- pick_pairs(tr, tau)
  pr_lab <- if (nrow(pr_ij)) cbind(tr$tip.label[pr_ij[, 1]], tr$tip.label[pr_ij[, 2]]) else NULL
  conv <- bgmyc.convergence(ch, focal_tips = focal, pairs = pr_lab)
  sm <- conv[["summary"]]
  D <- data.frame(run = tag, quantity = sm[["parameter"]],
                  hard = sm[["parameter"]] %in% hard_q,
                  constant = is.na(sm[["Rhat"]]) & is.na(sm[["ESS_bulk"]]),
                  Rhat = sm[["Rhat"]], ESS_bulk = sm[["ESS_bulk"]], ESS_tail = sm[["ESS_tail"]],
                  stringsAsFactors = FALSE)
  D[["class"]] <- ifelse(D[["hard"]], "hard",
                         ifelse(grepl("^cspec_", D[["quantity"]]), "pair", "focal"))
  D[["gate_rhat"]] <- ifelse(D[["constant"]], ifelse(D[["hard"]], FALSE, NA),
                             D[["Rhat"]] < 1.01)
  D[["gate_bulk"]] <- ifelse(D[["constant"]], ifelse(D[["hard"]], FALSE, NA),
                             D[["ESS_bulk"]] >= 400)
  D[["gate_tail"]] <- ifelse(D[["constant"]] | !(D[["quantity"]] %in% tail_q), NA,
                             D[["ESS_tail"]] >= 400)
  D[["idx_in_run"]] <- seq_len(nrow(D))
  fail <- (!is.na(D[["gate_rhat"]]) & !D[["gate_rhat"]]) |
    (!is.na(D[["gate_bulk"]]) & !D[["gate_bulk"]]) |
    (!is.na(D[["gate_tail"]]) & !D[["gate_tail"]])
  hard_na <- D[["hard"]] & (is.na(D[["Rhat"]]) | is.na(D[["ESS_bulk"]]))
  soft <- D[D[["class"]] != "hard" & !D[["constant"]], ]
  pm <- spec.probmat(pl); p <- bgmyc.partitions(pl)
  modal <- p[["partitions"]][which.max(p[["weights"]]), ]
  names(modal) <- p[["tips"]]
  list(D = D, pass = !any(fail) && !any(hard_na), n_fail = sum(fail),
       soft_min_bulk = if (nrow(soft)) min(soft[["ESS_bulk"]]) else NA_real_,
       t_mean = mean(t_pool), t_med = stats::median(t_pool),
       hpd = hpd_discrete(t_pool, 0.95), sd_t = stats::sd(t_pool),
       pm = pm, modal = modal, U = p[["n_unique"]],
       nclust = length(unique(modal)), conv = conv)
}
run_one <- function(tag, tr, sd, mcmc, scale) {
  ch <- suppressMessages(bgmyc.chains(tr, mcmc = mcmc, burnin = 5000, thinning = 50,
                                      py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL, scale = scale,
                                      start = NULL, nchains = 4L, seed = sd, cores = 4L, dispersed = TRUE))
  saveRDS(ch, file.path(BD, paste0("local_b3f_chains_", tag, ".rds")))
  analyze(ch, tr, tag)
}
report_run <- function(r, tag) {
  say("── ", tag, ": ", ifelse(r$pass, "ПРОХОДИТ", "НЕ ПРОХОДИТ"),
      "; провалов ", r$n_fail, "; sd(t) ", round(r$sd_t, 2),
      "; mean t ", round(r$t_mean, 2), "; HPD [", r$hpd[1], ", ", r$hpd[2], "]")
  if (r$n_fail) {
    f <- r$D[(!is.na(r$D[["gate_rhat"]]) & !r$D[["gate_rhat"]]) |
               (!is.na(r$D[["gate_bulk"]]) & !r$D[["gate_bulk"]]) |
               (!is.na(r$D[["gate_tail"]]) & !r$D[["gate_tail"]]), ]
    for (cl in c("hard", "focal", "pair")) {
      z <- f[f[["class"]] == cl, ]
      if (!nrow(z)) next
      say(sprintf("   %-6s %3d провалов: индексы внутри прогона %s",
                  cl, nrow(z), paste(head(z[["idx_in_run"]], 12), collapse = ", ")))
      if (any(z[["Rhat"]] >= 1.01, na.rm = TRUE))
        say(sprintf("        R̂: %.4f–%.4f", min(z[["Rhat"]], na.rm = TRUE), max(z[["Rhat"]], na.rm = TRUE)))
      if (any(!is.na(z[["gate_bulk"]]) & !z[["gate_bulk"]]))
        say(sprintf("        bulk: %.0f–%.0f", min(z[["ESS_bulk"]], na.rm = TRUE), max(z[["ESS_bulk"]], na.rm = TRUE)))
    }
  }
}

# ── Пилот: T_idx1, seed 42, 50k ──
say("\n══ ПИЛОТ (различает H1/H2) ══")
ch0 <- readRDS(file.path(BD, "local_b3_chains_T_idx1_seed42.rds"))
r0 <- analyze(ch0, TREES[["T_idx1"]], "T_idx1_seed42_V0")
rA <- run_one("T_idx1_seed42_VA", TREES[["T_idx1"]], 42L, 50000, SCA)
rB <- run_one("T_idx1_seed42_VB", TREES[["T_idx1"]], 42L, 50000, SCB)
pil <- list(V0 = r0, VA = rA, VB = rB)
for (nm in names(pil)) report_run(pil[[nm]], paste0("пилот ", nm))
passing <- names(pil)[vapply(pil, function(r) r$pass, logical(1))]
if (length(passing)) {
  winner <- passing[which.max(vapply(passing, function(nm) pil[[nm]]$soft_min_bulk, numeric(1)))]
  conf_mcmc <- 50000; conf_scale <- switch(winner, V0 = SC0, VA = SCA, VB = SCB)
  say("Победитель пилота: ", winner, " -> подтверждение 6 прогонов × 50k")
} else {
  winner <- "нет"; conf_mcmc <- 200000; conf_scale <- SC0
  say("Пилот не исправил 50k -> подтверждение 6 прогонов × 200k с V0")
}

# ── Подтверждающий прогон: 3 дерева × 2 зерна ──
say("\n══ ПОДТВЕРЖДЕНИЕ: ", 3 * 2, " прогонов × ", conf_mcmc, " ══")
res <- list(); rows <- list()
for (tn in names(TREES)) for (sd in c(42L, 7L)) {
  tag <- paste0(tn, "_seed", sd)
  res[[tag]] <- run_one(paste0(tag, "_conf"), TREES[[tn]], sd, conf_mcmc, conf_scale)
  res[[tag]][["tree"]] <- tn; res[[tag]][["seed"]] <- sd
  rows[[tag]] <- data.frame(b3 = tag, conf_run = paste0(tag, "_conf"),
                            pass_b3 = NA, pass_conf = res[[tag]]$pass,
                            mcmc_conf = conf_mcmc, stringsAsFactors = FALSE)
  report_run(res[[tag]], paste0("подтверждение ", tag, " (", conf_mcmc, ")"))
}

# ── Непрерывность: ответы против исходных B3-прогонов (50k, V0) ──
say("\n── Непрерывность: подтверждение против B3 (50k, V0) ──")
cont <- list()
for (tn in names(TREES)) for (sd in c(42L, 7L)) {
  tag <- paste0(tn, "_seed", sd)
  f_old <- file.path(BD, paste0("local_b3_chains_", tag, ".rds"))
  if (!file.exists(f_old)) next
  ro <- analyze(readRDS(f_old), TREES[[tn]], tag)
  rn <- res[[tag]]
  common <- sort(intersect(rownames(ro$pm), rownames(rn$pm)))
  d <- abs(ro$pm[common, common] - rn$pm[common, common])
  i1 <- ro$hpd[1]:ro$hpd[2]; i2 <- rn$hpd[1]:rn$hpd[2]
  cont[[tag]] <- data.frame(run = tag, d_mean_t = rn$t_mean - ro$t_mean,
                            hpd_jaccard = length(intersect(i1, i2)) / length(union(i1, i2)),
                            max_d_probmat = max(d), mean_d_probmat = mean(d),
                            ARI = aricode::ARI(as.integer(rn$modal[common]), as.integer(ro$modal[common])),
                            VI_nats = vi_nats(rn$modal[common], ro$modal[common]), stringsAsFactors = FALSE)
}
CON <- do.call(rbind, cont)
say(paste(capture.output(print(CON, row.names = FALSE, digits = 4)), collapse = "\n"))

# ── Устойчивость внутри подтверждающих прогонов ──
cmp <- function(a, b) {
  r1 <- res[[a]]; r2 <- res[[b]]
  common <- sort(intersect(rownames(r1$pm), rownames(r2$pm)))
  d <- abs(r1$pm[common, common] - r2$pm[common, common])
  i1 <- r1$hpd[1]:r1$hpd[2]; i2 <- r2$hpd[1]:r2$hpd[2]
  data.frame(run_a = a, run_b = b, d_mean_t = r1$t_mean - r2$t_mean,
             d_median_t = r1$t_med - r2$t_med,
             hpd_jaccard = length(intersect(i1, i2)) / length(union(i1, i2)),
             max_d_probmat = max(d), mean_d_probmat = mean(d),
             ARI = aricode::ARI(as.integer(r1$modal[common]), as.integer(r2$modal[common])),
             VI_nats = vi_nats(r1$modal[common], r2$modal[common]), stringsAsFactors = FALSE)
}
S1 <- do.call(rbind, lapply(names(TREES), function(tn)
  cmp(paste0(tn, "_seed42"), paste0(tn, "_seed7"))))
S2 <- do.call(rbind, lapply(c(42L, 7L), function(sd) do.call(rbind,
                                                             lapply(list(c("MCC220","T_idx1"), c("MCC220","T_idx50"), c("T_idx1","T_idx50")),
                                                                    function(pr) cmp(paste0(pr[1], "_seed", sd), paste0(pr[2], "_seed", sd))))))
say("\n── Устойчивость к зерну (подтверждение) ──")
say(paste(capture.output(print(S1, row.names = FALSE, digits = 4)), collapse = "\n"))

D_all <- do.call(rbind, lapply(res, function(r) {
  d <- r$D; d[["run"]] <- paste0(d[["run"]]); d }))
write.csv(D_all, file.path(BD, "local_b3f_convergence.csv"), row.names = FALSE)
write.csv(rbind(data.frame(kind = "seed", S1), data.frame(kind = "tree", S2)),
          file.path(BD, "b3f_stability.csv"), row.names = FALSE)
write.csv(CON, file.path(BD, "b3f_continuity.csv"), row.names = FALSE)

all_ok <- all(vapply(res, function(r) r$pass, logical(1)))
say("\n══ ИТОГ ══")
say("Победитель пилота: ", winner, "; подтверждение: ", conf_mcmc, " итераций")
say("РЕШЕНИЕ B3 (ворота сходимости): ", ifelse(all_ok, "ПРОЙДЕНЫ", "НЕ ПРОЙДЕНЫ"))
say("Точность на природных данных не утверждается.")
say("Готово: ", format(Sys.time()))