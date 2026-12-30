# ── 2.5d: S4 ярус 2 — 21 дерево × 4 цепи × 200k, сверка с ярусом 1 ──────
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
one <- function(job) {
  set.seed(job[["seed"]])
  mm <- job[["mcmc"]];   if (is.null(mm)) mm <- 200000L
  bb <- job[["burnin"]]; if (is.null(bb)) bb <- 20000L
  th <- job[["thinning"]]; if (is.null(th)) th <- 50L
  bgmyc.singlephy(job[["tree"]], mcmc = mm, burnin = bb, thinning = th,
                  py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                  scale = job[["scale"]], start = c(1, 1, job[["t0"]]))
}

main <- function() {
  con <- file(file.path(SD, "step_25d.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("2.5d:", format(Sys.time()), "| bGMYC4",
      as.character(packageVersion("bGMYC4")), "\n")
  fx <- readRDS(file.path(SD, "s4", "fixtures.rds"))
  stopifnot(unname(tools::md5sum(file.path(SD, "s4", "fixtures.rds"))) ==
              "8fad4a85259fe0b0d47d35cebc906bb6", length(fx) == 420L)
  r1 <- read.csv(file.path(SD, "s4_tier1_rows.csv"))
  stopifnot(nrow(r1) == 420L)
  cat("freeze md5 OK | ярус 1:", nrow(r1), "строк\n")
  
  cells <- sort(unique(r1$cell)); picks <- list()
  for (cl in cells) {
    x <- r1[r1$cell == cl, ]
    bad <- x[!x$ess_ok, ]; good <- x[x$ess_ok, ]
    stopifnot(nrow(bad) >= 2L, nrow(good) >= 1L)
    bad <- bad[order(bad$ESS_min, bad$name), ]
    good <- good[order(-good$ESS_min, good$name), ]
    nm <- c(bad$name[1], bad$name[ceiling(nrow(bad) / 2)], good$name[1])
    stopifnot(length(unique(nm)) == 3L)
    for (i in 1:3) picks[[length(picks) + 1L]] <- data.frame(
      name = nm[i], cell = cl, role = c("worst", "median_flag", "control")[i])
  }
  sel <- do.call(rbind, picks)
  cat("выбор 21 дерева:\n"); print(sel, row.names = FALSE)
  
  tc <- read.csv(file.path(SD, "tune_s1a.csv"))
  jobs <- list()
  for (i in seq_len(nrow(sel))) {
    z <- fx[[sel$name[i]]]; tr <- z$tree; NN <- tr$Nnode
    sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
    t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
    for (j in 1:4) jobs[[length(jobs) + 1L]] <- list(
      name = sel$name[i], tree = tr, scale = sc, t0 = t0s[j], seed = 2400L + j)
  }
  
  cl1 <- makeCluster(1L)
  clusterEvalQ(cl1, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) }); NULL })
  clusterExport(cl1, "one")
  fld <- clusterEvalQ(cl1, { set.seed(1); tr <- ape::rcoal(12)
  r <- bgmyc.singlephy(tr, mcmc = 300, burnin = 30, thinning = 10)
  !is.null(bgmyc.ball(bgmyc.partitions(r))$median_mass) })[[1]]
  stopifnot("установленный пакет старее исходников — переустанови ветку" = isTRUE(fld))
  sm <- parLapply(cl1, lapply(jobs[c(1, 25)], function(j) {
    j$mcmc <- 1000L; j$burnin <- 200L; j$thinning <- 10L; j }), one)
  stopCluster(cl1)
  stopifnot(all(vapply(sm, function(r) is.matrix(r[["par"]]) && ncol(r[["par"]]) == 4L,
                       logical(1))))
  cat("смоук + страж поля: OK\n")
  
  cl <- makeCluster(16L)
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
  gates <- list(); answers <- list(); all_ok <- TRUE
  for (i in seq_len(nrow(sel))) {
    nm <- sel$name[i]; z <- fx[[nm]]; tr <- z$tree
    ch <- res[which(vapply(jobs, function(j) j$name == nm, logical(1)))]
    P <- ch[[1]][["par"]]; stopifnot(ncol(P) == 4L)
    g_ok <- TRUE
    for (k in 1:4) {
      M <- do.call(cbind, lapply(ch, function(r) r[["par"]][, k]))
      eb <- ess_bulk(M); et <- ess_tail(M); rh <- rhat_imp(M)
      ok <- is.finite(eb) && eb >= 400 && is.finite(rh) && rh < 1.01
      if (k != 3L) ok <- ok && is.finite(et) && et >= 400
      g_ok <- g_ok && ok; all_ok <- all_ok && ok
      gates[[length(gates) + 1L]] <- data.frame(name = nm, cell = sel$cell[i],
                                                role = sel$role[i], param = cn[k], ESS_bulk = round(eb, 1),
                                                ESS_tail = round(et, 1), Rhat = round(rh, 5), gate = ok)
    }
    dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
    mk <- function(PP) structure(list(tree = tr, par = PP, mrca = dp$mrca.nodes),
                                 class = "singlebgmyc")
    pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
    map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
    prow <- function(t) pa$partitions[map[[as.character(t)]], ]
    truth <- z$truth; tt <- truth[pa$tips]
    f1s <- vapply(tv, function(t) pair_f1(tt, prow(t)), numeric(1))
    io <- which.max(f1s); orc <- setNames(pa$partitions[io, ], pa$tips)
    chm <- structure(ch, class = "multibgmyc")
    p <- bgmyc.partitions(chm); m <- bgmyc.median(p)
    med <- p$partitions[m$row, ]; tvv <- truth[p$tips]; oc <- orc[p$tips]
    b <- bgmyc.ball(p, m, 0.95)
    f1 <- pair_f1(tvv, med); vi_t <- VI(tvv, med); vi_o <- VI(med, oc)
    pp <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
    answers[[length(answers) + 1L]] <- data.frame(name = nm, cell = sel$cell[i],
                                                  role = sel$role[i], S = z$S, S_obs = z$S_obs, k_post = max(med), F1 = f1,
                                                  macroF1 = macro_f1(tvv, med),
                                                  ARI = aricode::ARI(as.integer(factor(tvv)), as.integer(factor(med))),
                                                  F1_best = f1s[io], gap_oracle = f1s[io] - f1, VI_truth = vi_t, VI_oracle = vi_o,
                                                  r95 = b$radius, median_mass = b$median_mass, U = p$n_unique,
                                                  cover_truth = vi_t <= b$radius, orc_in_ball = vi_o <= b$radius,
                                                  rate_gap = rate_gap(pp, dp), gates_ok = g_ok,
                                                  t_med = paste(vapply(ch, function(r) median(r[["par"]][, 3]), numeric(1)),
                                                                collapse = "/"))
    if (i == 1L) {
      cat("\nсверка разрыва на", nm, "\n")
      cat("мой rate_gap (цепь 1):", round(rate_gap(ch[[1]][["par"]], dp), 4), "\n")
      cr <- tryCatch(bGMYC4::checkrates(ch[[1]]), error = function(e) e)
      if (inherits(cr, "error")) cat("checkrates ошибка:", conditionMessage(cr), "\n")
      else { cat("checkrates str:\n"); str(cr, max.level = 2) }
    }
  }
  gtab <- do.call(rbind, gates); atab <- do.call(rbind, answers)
  cat("\nВОРОТА (флаги):\n"); print(gtab[!gtab$gate, ], row.names = FALSE)
  cat("\nОТВЕТЫ яруса 2:\n"); print(atab, row.names = FALSE, digits = 4)
  
  j <- match(atab$name, r1$name)
  cmp <- data.frame(name = atab$name, cell = atab$cell, role = atab$role,
                    ESS_t1 = round(r1$ESS_min[j], 1), gates_t2 = atab$gates_ok,
                    F1_t1 = round(r1$F1[j], 4), F1_t2 = round(atab$F1, 4),
                    dF1 = round(atab$F1 - r1$F1[j], 4),
                    k_t1 = r1$k_post[j], k_t2 = atab$k_post, dk = atab$k_post - r1$k_post[j])
  cmp$shift <- abs(cmp$dF1) > 0.05 | abs(cmp$dk) > 2
  cat("\nСВЕРКА ЯРУСОВ:\n"); print(cmp, row.names = FALSE)
  fl <- cmp[cmp$role != "control", ]; co <- cmp[cmp$role == "control", ]
  cat(sprintf("\nсдвинулись флагнутые: %d/%d (%.0f%%) | контроли: %d/%d\n",
              sum(fl$shift), nrow(fl), 100 * mean(fl$shift), sum(co$shift), nrow(co)))
  cat("ЯРУС 1 НЕНАДЁЖЕН (>=50% флагнутых сдвинулись):", mean(fl$shift) >= 0.5, "\n")
  cat("ВСЕ ВОРОТА ЯРУСА 2 ПРОЙДЕНЫ:", all_ok, "\n")
  write.csv(gtab, file.path(SD, "s4_tier2_gates.csv"), row.names = FALSE)
  write.csv(atab, file.path(SD, "s4_tier2_answers.csv"), row.names = FALSE)
  write.csv(cmp, file.path(SD, "s4_tier2_compare.csv"), row.names = FALSE)
  cat("\nСохранено: s4_tier2_gates/answers/compare.csv, step_25d.txt\n")
}
main()