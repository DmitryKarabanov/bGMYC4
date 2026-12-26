# ── 2.5e: зонд смешивания — 2 дерева × 4 цепи × 500k ────────────────────
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape); library(parallel) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

one <- function(job) {
  set.seed(job[["seed"]])
  mm <- job[["mcmc"]];   if (is.null(mm)) mm <- 500000L
  bb <- job[["burnin"]]; if (is.null(bb)) bb <- 50000L
  th <- job[["thinning"]]; if (is.null(th)) th <- 50L
  bgmyc.singlephy(job[["tree"]], mcmc = mm, burnin = bb, thinning = th,
                  py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                  scale = job[["scale"]], start = c(1, 1, job[["t0"]]))
}
tv_max <- function(ch) {
  ts <- lapply(ch, function(r) r[["par"]][, 3])
  sup <- sort(unique(unlist(ts, use.names = FALSE)))
  P <- vapply(ts, function(t) tabulate(match(t, sup), nbins = length(sup)) / length(t),
              numeric(length(sup)))
  if (is.null(dim(P))) P <- matrix(P, nrow = length(sup))
  pr <- combn(ncol(P), 2)
  max(apply(pr, 2, function(ij) 0.5 * sum(abs(P[, ij[1]] - P[, ij[2]]))))
}
top_modes <- function(t, k = 5L) {
  tb <- sort(table(t), decreasing = TRUE)
  n <- min(k, length(tb))
  data.frame(t = as.integer(names(tb))[seq_len(n)],
             share = round(as.numeric(tb)[seq_len(n)] / length(t), 4))
}

main <- function() {
  con <- file(file.path(SD, "step_25e.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("2.5e:", format(Sys.time()), "| bGMYC4",
      as.character(packageVersion("bGMYC4")), "\n")
  fx <- readRDS(file.path(SD, "s4", "fixtures.rds"))
  stopifnot(unname(tools::md5sum(file.path(SD, "s4", "fixtures.rds"))) ==
              "8fad4a85259fe0b0d47d35cebc906bb6")
  fids <- c("s4_S40_r06__base", "s4_S20_r19__A_rand_40")
  stopifnot(all(fids %in% names(fx)))
  tc <- read.csv(file.path(SD, "tune_s1a.csv"))
  a2 <- read.csv(file.path(SD, "s4_tier2_answers.csv"))
  g2 <- read.csv(file.path(SD, "s4_tier2_gates.csv"))
  r1 <- read.csv(file.path(SD, "s4_tier1_rows.csv"))
  jobs <- list()
  for (fid in fids) {
    z <- fx[[fid]]; tr <- z$tree; NN <- tr$Nnode
    sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
    t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
    for (j in 1:4) jobs[[length(jobs) + 1L]] <- list(
      fid = fid, tree = tr, scale = sc, t0 = t0s[j], seed = 2400L + j)
  }
  cl1 <- makeCluster(1L)
  clusterEvalQ(cl1, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) }); NULL })
  clusterExport(cl1, "one")
  fld <- clusterEvalQ(cl1, { set.seed(1); tr <- ape::rcoal(12)
    r <- bgmyc.singlephy(tr, mcmc = 300, burnin = 30, thinning = 10)
    !is.null(bgmyc.ball(bgmyc.partitions(r))$median_mass) })[[1]]
  stopifnot("установленный пакет старее исходников — переустанови ветку" = isTRUE(fld))
  sm <- parLapply(cl1, lapply(jobs[c(1, 5)], function(j) {
    j$mcmc <- 1000L; j$burnin <- 200L; j$thinning <- 10L; j }), one)
  stopCluster(cl1)
  stopifnot(all(vapply(sm, function(r) is.matrix(r[["par"]]) && ncol(r[["par"]]) == 4L,
                       logical(1))))
  cat("смоук + страж поля: OK\n")
  cl <- makeCluster(8L)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterEvalQ(cl, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) }); NULL })
  clusterExport(cl, "one")
  t0 <- Sys.time()
  res <- parLapply(cl, jobs, one)
  cat("прогон:", round(difftime(Sys.time(), t0, units = "mins"), 1), "мин\n")
  ess_bulk <- getFromNamespace(".ess_bulk", "bGMYC4")
  ess_tail <- getFromNamespace(".ess_tail", "bGMYC4")
  rhat_imp <- getFromNamespace(".rhat", "bGMYC4")
  VI <- getFromNamespace(".vi", "bGMYC4")
  cn <- c("py", "pc", "t", "logpost")
  gates <- list(); answers <- list(); hist <- list(); cmp <- list()
  for (fid in fids) {
    z <- fx[[fid]]; tr <- z$tree
    ch <- res[which(vapply(jobs, function(j) j$fid == fid, logical(1)))]
    P <- ch[[1]][["par"]]; stopifnot(ncol(P) == 4L)
    cat("\n==", fid, "== цепей:", length(ch), "| n/цепь:", nrow(P), "\n")
    g_ok <- TRUE; rhat_t <- NA_real_; ess_t <- NA_real_
    for (k in 1:4) {
      M <- do.call(cbind, lapply(ch, function(r) r[["par"]][, k]))
      eb <- ess_bulk(M); et <- ess_tail(M); rh <- rhat_imp(M)
      ok <- is.finite(eb) && eb >= 400 && is.finite(rh) && rh < 1.01
      if (k != 3L) ok <- ok && is.finite(et) && et >= 400
      g_ok <- g_ok && ok
      if (k == 3L) { rhat_t <- rh; ess_t <- eb }
      gates[[length(gates) + 1L]] <- data.frame(fid = fid, param = cn[k],
        ESS_bulk = round(eb, 1), ESS_tail = round(et, 1), Rhat = round(rh, 5), gate = ok)
    }
    tv <- tv_max(ch)
    h <- do.call(rbind, lapply(seq_along(ch), function(j) {
      t <- ch[[j]][["par"]][, 3]; tm <- top_modes(t)
      data.frame(fid = fid, chain = j, rank = seq_len(nrow(tm)), t = tm$t,
                 share = tm$share, med = median(t), mean = round(mean(t), 2))
    }))
    hist[[length(hist) + 1L]] <- h
    cat("гистограммы порогов (топ-5 на цепь):\n"); print(h, row.names = FALSE)
    cat("max pairwise TV:", round(tv, 4), "\n")
    chm <- structure(ch, class = "multibgmyc")
    p <- bgmyc.partitions(chm); m <- bgmyc.median(p)
    med <- p$partitions[m$row, ]; tvv <- z$truth[p$tips]
    b <- bgmyc.ball(p, m, 0.95); f1 <- pair_f1(tvv, med)
    answers[[length(answers) + 1L]] <- data.frame(fid = fid, k_post = max(med),
      F1 = round(f1, 4), VI_truth = round(VI(tvv, med), 4),
      r95 = round(b$radius, 4), median_mass = round(b$median_mass, 4),
      U = p$n_unique, gates_ok = g_ok, maxTV = round(tv, 4),
      t_med = paste(vapply(ch, function(r) median(r[["par"]][, 3]), numeric(1)),
                    collapse = "/"))
    a2r <- a2[a2$name == fid, ]; g2t <- g2[g2$name == fid & g2$param == "t", ]
    r1r <- r1[r1$name == fid, ]
    stopifnot(nrow(a2r) == 1L, nrow(g2t) == 1L, nrow(r1r) == 1L)
    dF1 <- f1 - a2r$F1; dk <- max(med) - a2r$k_post
    lab <- if (!is.finite(rhat_t) && tv <= 0.10) "вырожденный апостериор"
           else if (g_ok && tv <= 0.10) "медленное смешивание: сошлось на 500k"
           else if ((is.finite(rhat_t) && rhat_t >= 1.01) || tv > 0.30)
             "мультимодальность/запирание"
           else "промежуточно: ещё медленно"
    cmp[[length(cmp) + 1L]] <- data.frame(fid = fid,
      Rhat_t_200k = g2t$Rhat, ESS_t_200k = g2t$ESS_bulk,
      Rhat_t_500k = round(rhat_t, 5), ESS_t_500k = round(ess_t, 1),
      F1_t1 = r1r$F1, F1_200k = a2r$F1, F1_500k = round(f1, 4),
      k_t1 = r1r$k_post, k_200k = a2r$k_post, k_500k = max(med),
      dF1 = round(dF1, 4), dk = dk, shift = abs(dF1) > 0.05 || abs(dk) > 2,
      maxTV = round(tv, 4), verdict = lab)
  }
  gtab <- do.call(rbind, gates); atab <- do.call(rbind, answers)
  htab <- do.call(rbind, hist); ctab <- do.call(rbind, cmp)
  cat("\nВОРОТА:\n"); print(gtab, row.names = FALSE, digits = 5)
  cat("\nОТВЕТЫ:\n"); print(atab, row.names = FALSE, digits = 4)
  cat("\nСВЕРКА С 200k И ВЕРДИКТ:\n"); print(ctab, row.names = FALSE)
  write.csv(gtab, file.path(SD, "s4_mix_gates.csv"), row.names = FALSE)
  write.csv(atab, file.path(SD, "s4_mix_answers.csv"), row.names = FALSE)
  write.csv(htab, file.path(SD, "s4_mix_hist.csv"), row.names = FALSE)
  write.csv(ctab, file.path(SD, "s4_mix_compare.csv"), row.names = FALSE)
  cat("\nСохранено: s4_mix_gates/answers/hist/compare.csv, step_25e.txt\n")
}
main()