# ── 2.5c: S4 ярус 1 — 420 цепей, метрики, парные ΔF1, вердикт зоны ──────
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape); library(parallel) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
stopifnot(requireNamespace("aricode", quietly = TRUE))

macro_f1 <- function(truth, pred) {
  tb <- table(truth, pred); rs <- rowSums(tb); cs <- colSums(tb)
  mean(vapply(seq_len(nrow(tb)), function(i) {
    if (rs[i] == 0) return(0)
    pr <- tb[i, ] / cs; rc <- tb[i, ] / rs[i]
    f <- ifelse(pr + rc > 0, 2 * pr * rc / (pr + rc), 0); max(f)
  }, numeric(1)))
}
rate_gap <- function(par, data) {
  g <- vapply(seq_len(nrow(par)), function(i) {
    ti <- as.integer(par[i, 3])
    if (ti < 2 || ti > length(data$n)) return(NA_real_)
    n <- data$n[[ti]]; if (n == 0) return(NA_real_)
    mat <- data$list.i.mat[[ti]]; sv <- data$list.s.nod[[ti]]; x <- data$internod
    p <- c(rep(par[i, 2], n), par[i, 1]); mp <- mat^p; mp[mat == 0] <- 0
    Dy <- sum(mp[n + 1, ] * x); Ey <- sum(sv[n + 1, ])
    if (Dy <= 0 || Ey <= 0) return(NA_real_)
    Dc <- as.numeric(mp[seq_len(n), , drop = FALSE] %*% x)
    Ec <- as.numeric(rowSums(sv[seq_len(n), , drop = FALSE]))
    if (any(Dc <= 0) || sum(Dc) <= 0) return(NA_real_)
    (sum(Ec) / sum(Dc)) / (Ey / Dy)
  }, numeric(1))
  stats::median(g, na.rm = TRUE)
}
run_one <- function(job) {
  set.seed(job[["seed"]])
  mm <- job[["mcmc"]];   if (is.null(mm)) mm <- 50000L
  bb <- job[["burnin"]]; if (is.null(bb)) bb <- 5000L
  th <- job[["thinning"]]; if (is.null(th)) th <- 50L
  tr <- job[["tree"]]
  res <- bgmyc.singlephy(tr, mcmc = mm, burnin = bb, thinning = th,
                         py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                         scale = job[["scale"]])
  par <- res[["par"]]; stopifnot(ncol(par) == 4L)
  dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  truth <- job[["truth"]]; tt <- truth[pa$tips]
  f1s <- vapply(tv, function(t) pair_f1(tt, prow(t)), numeric(1))
  io <- which.max(f1s); orc <- setNames(pa$partitions[io, ], pa$tips)
  p <- bgmyc.partitions(res); m <- bgmyc.median(p)
  med <- p$partitions[m$row, ]; tvv <- truth[p$tips]; oc <- orc[p$tips]
  b <- bgmyc.ball(p, m, 0.95)
  VI <- getFromNamespace(".vi", "bGMYC4")
  EB <- getFromNamespace(".ess_bulk", "bGMYC4")
  eb <- vapply(1:4, function(k) EB(par[, k]), numeric(1))
  f1 <- pair_f1(tvv, med); vi_t <- VI(tvv, med); vi_o <- VI(med, oc)
  data.frame(name = job[["name"]], base = job[["base"]], cell = job[["cell"]],
             S = job[["S"]], S_obs = job[["S_obs"]], n_tips = ape::Ntip(tr),
             k_post = max(med), F1 = f1, macroF1 = macro_f1(tvv, med),
             ARI = aricode::ARI(as.integer(factor(tvv)), as.integer(factor(med))),
             bias = max(med) - job[["S_obs"]], F1_best = f1s[io], k_best = max(orc),
             gap_oracle = f1s[io] - f1, VI_truth = vi_t, VI_oracle = vi_o,
             r95 = b$radius, median_mass = b$median_mass, median_exact = isTRUE(m$exact),
             U = p$n_unique, cover_truth = vi_t <= b$radius, orc_in_ball = vi_o <= b$radius,
             rate_gap = rate_gap(par, dp), t_med = stats::median(par[, 3]),
             ESS_min = min(eb), ESS_t = eb[3], ess_ok = all(is.finite(eb) & eb >= 400),
             n_samples = nrow(par))
}

main <- function() {
  con <- file(file.path(SD, "step_25c.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("2.5c:", format(Sys.time()), "| bGMYC4",
      as.character(packageVersion("bGMYC4")), "\n")
  fx <- readRDS(file.path(SD, "s4", "fixtures.rds"))
  stopifnot(unname(tools::md5sum(file.path(SD, "s4", "fixtures.rds"))) ==
              "8fad4a85259fe0b0d47d35cebc906bb6", length(fx) == 420L)
  cat("freeze md5 OK | деревьев:", length(fx), "\n")
  tc <- read.csv(file.path(SD, "tune_s1a.csv"))
  mkjob <- function(z, mm = NULL, bb = NULL, th = NULL) {
    sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
    list(name = z$name, base = z$base, cell = z$cell, S = z$S, S_obs = z$S_obs,
         tree = z$tree, truth = z$truth, scale = sc, seed = 42L,
         mcmc = mm, burnin = bb, thinning = th)
  }
  jobs <- lapply(fx, mkjob)
  cl1 <- makeCluster(1L)
  clusterEvalQ(cl1, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
    library(aricode); source("C:/GEN/bGMYC4/benchmarks/sim/fixture_lib.R"); NULL })
  clusterExport(cl1, c("macro_f1", "rate_gap", "run_one"))
  stopifnot(clusterEvalQ(cl1, exists("bgmyc.singlephy", where = asNamespace("bGMYC4")))[[1]])
  fld <- clusterEvalQ(cl1, { set.seed(1); tr <- ape::rcoal(12)
  r <- bgmyc.singlephy(tr, mcmc = 300, burnin = 30, thinning = 10)
  !is.null(bgmyc.ball(bgmyc.partitions(r))$median_mass) })[[1]]
  stopifnot("установленный пакет старее исходников: нет bgmyc.ball()$median_mass — переустанови ветку" = isTRUE(fld))
  sm <- parLapply(cl1, lapply(fx[c(1L, 5L)], mkjob, mm = 1000L, bb = 200L, th = 10L), run_one)
  stopCluster(cl1)
  stopifnot(all(vapply(sm, function(r) is.data.frame(r) && nrow(r) == 1L, logical(1))))
  cat("смоук.metric-путь OK:\n"); print(sm[[1]][, c("name", "F1", "macroF1", "ARI",
                                                    "rate_gap", "r95")], row.names = FALSE)
  cl <- makeCluster(16L)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterEvalQ(cl, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
    library(aricode); source("C:/GEN/bGMYC4/benchmarks/sim/fixture_lib.R"); NULL })
  clusterExport(cl, c("macro_f1", "rate_gap", "run_one"))
  t0 <- Sys.time()
  res <- parLapply(cl, jobs, run_one)
  cat("прогон:", round(difftime(Sys.time(), t0, units = "mins"), 1), "мин\n")
  rows <- do.call(rbind, res)
  stopifnot(nrow(rows) == 420L)
  bf <- setNames(rows$F1[rows$cell == "base"], rows$base[rows$cell == "base"])
  rows$dF1 <- rows$F1 - bf[rows$base]
  write.csv(rows, file.path(SD, "s4_tier1_rows.csv"), row.names = FALSE)
  cells <- sort(unique(rows$cell))
  summ <- do.call(rbind, lapply(seq_along(cells), function(i) {
    cl <- cells[i]; x <- rows[rows$cell == cl, ]; d <- x$dF1
    set.seed(1000L + i)
    boot <- replicate(2000, mean(sample(d, length(d), TRUE)))
    ci <- stats::quantile(boot, c(0.025, 0.975))
    g10 <- mean(x$rate_gap >= 10)
    data.frame(cell = cl, n = nrow(x), F1_med = round(median(x$F1), 4),
               F1_mean = round(mean(x$F1), 4), macroF1_med = round(median(x$macroF1), 4),
               ARI_med = round(median(x$ARI), 4), bias_mean = round(mean(x$bias), 2),
               rmse_k = round(sqrt(mean(x$bias^2)), 2),
               gap_orc_med = round(median(x$gap_oracle), 4), r95_med = round(median(x$r95), 4),
               cover_share = round(mean(x$cover_truth), 3), gap10_share = round(g10, 3),
               dF1_mean = round(mean(d), 4), dF1_lo = round(ci[1], 4), dF1_hi = round(ci[2], 4),
               ess_flags = sum(!x$ess_ok),
               zone = (ci[1] >= -0.05) && (g10 >= 0.90), alarm = median(x$F1) < 0.90)
  }))
  cat("\nСВОДКА ПО ЯЧЕЙКАМ:\n"); print(summ, row.names = FALSE)
  cat("\nESS-флаги (деревья):\n")
  print(rows[!rows$ess_ok, c("name", "cell", "ESS_min", "ESS_t", "t_med")], row.names = FALSE)
  cat("\nВЕРДИКТ ЗОНЫ (объявленные критерии):\n")
  for (i in seq_len(nrow(summ)))
    cat(sprintf("  %-11s зона=%s тревога=%s\n", summ$cell[i], summ$zone[i], summ$alarm[i]))
  write.csv(summ, file.path(SD, "s4_tier1_cells.csv"), row.names = FALSE)
  cat("\nСохранено: s4_tier1_rows.csv, s4_tier1_cells.csv, step_25c.txt\n")
}
main()