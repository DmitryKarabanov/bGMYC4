# ── B-зонд: перенос правила профиль→апостериор (6 x24, κ{1,∞}) ─────────
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape); library(parallel) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

rates_ps <- function(params, data, kappa) {
  ti <- as.integer(params[3]); n <- data$n[[ti]]
  mat <- data$list.i.mat[[ti]]; sv <- data$list.s.nod[[ti]]; x <- data$internod
  p <- c(rep(params[2], n), params[1]); mp <- mat^p; mp[mat == 0] <- 0
  idx <- seq_len(n)
  Dc <- if (n) as.numeric(mp[idx, , drop = FALSE] %*% x) else numeric(0)
  Ec <- if (n) as.numeric(rowSums(sv[idx, , drop = FALSE])) else numeric(0)
  Dy <- sum(mp[n + 1, ] * x); Ey <- sum(sv[n + 1, ])
  if (Dy <= 0 || (n && any(Dc <= 0))) return(NULL)
  l0 <- if (n) sum(Ec) / sum(Dc) else NA_real_
  lc <- if (!is.finite(kappa)) rep(l0, n) else (kappa + Ec) / (kappa / l0 + Dc)
  list(b = as.numeric(t(mp) %*% c(lc, Ey / Dy)), x = x)
}
lik_ps <- function(params, data, kappa) {
  ti <- as.integer(params[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(-Inf)
  r <- rates_ps(params, data, kappa); if (is.null(r)) return(-Inf)
  if (any(r$b <= 0)) return(-Inf)
  o <- sum(log(r$b) - r$b * r$x); if (is.finite(o)) o else -Inf
}
one <- function(job) {
  set.seed(job[["seed"]])
  mm <- job[["mcmc"]];   if (is.null(mm)) mm <- 200000L
  bb <- job[["burnin"]]; if (is.null(bb)) bb <- 20000L
  th <- job[["thinning"]]; if (is.null(th)) th <- 50L
  if (is.finite(job[["kappa"]])) {
    lk <- function(p, d) lik_ps(p, d, job[["kappa"]])
    bgmyc.singlephy(job[["tree"]], mcmc = mm, burnin = bb, thinning = th,
                    py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                    scale = job[["scale"]], start = c(1, 1, job[["t0"]]),
                    likelihood = lk)
  } else {
    bgmyc.singlephy(job[["tree"]], mcmc = mm, burnin = bb, thinning = th,
                    py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                    scale = job[["scale"]], start = c(1, 1, job[["t0"]]))
  }
}

main <- function() {
  con <- file(file.path(SD, "step_bprobe.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("B-зонд:", format(Sys.time()), "| bGMYC4",
      as.character(packageVersion("bGMYC4")), "\n")
  fx <- readRDS(file.path(SD, "x24", "fixtures.rds"))
  stopifnot(unname(tools::md5sum(file.path(SD, "x24", "fixtures.rds"))) ==
              "3c8ffc62657d843bd366bc8ebb31ab90")
  dd <- read.csv(file.path(SD, "s24x_b3_fixtures.csv"))
  uc <- dd[dd$lab == "cure" & dd$safe & dd$t_k1 > dd$t_inf, ]
  nu <- dd[dd$lab == "neutral" & dd$safe & dd$t_k1 > dd$t_inf, ]
  ne <- dd[dd$lab == "neutral" & dd$safe & dd$t_k1 == dd$t_inf, ]
  dw <- dd[dd$lab == "damage" & !dd$safe, ]
  nd <- dd[dd$lab == "neutral" & !dd$safe, ]
  fids <- c(uc$name[which.max(uc$d)], uc$name[which.min(uc$d)],
            sort(nu$name)[1], sort(ne$name)[1],
            dw$name[which.min(dw$d)], sort(nd$name)[1])
  roles <- c("cure_strong", "cure_weak", "neutral_up", "neutral_eq",
             "damage_worst", "neutral_down")
  stopifnot(length(fids) == 6L, !anyNA(fids))
  cat("выбор:\n"); print(data.frame(fid = fids, role = roles), row.names = FALSE)
  tc <- read.csv(file.path(SD, "tune_s1a.csv"))
  jobs <- list()
  for (fid in fids) {
    z <- fx[[fid]]; tr <- z$tree; NN <- tr$Nnode
    sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
    t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
    for (kp in c(1, Inf)) for (j in 1:4)
      jobs[[length(jobs) + 1L]] <- list(fid = fid, kappa = kp, tree = tr,
                                        scale = sc, t0 = t0s[j], seed = 2400L + j)
  }
  cl1 <- makeCluster(1L)
  clusterEvalQ(cl1, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) }); NULL })
  clusterExport(cl1, c("rates_ps", "lik_ps", "one"))
  stopifnot(clusterEvalQ(cl1, exists("bgmyc.singlephy", where = asNamespace("bGMYC4")))[[1]])
  z1 <- fx[[fids[1]]]; sc1 <- as.numeric(tc[tc$S == z1$S, c("scale1", "scale2", "scale3")])
  sj <- lapply(c(1, Inf), function(kp) list(fid = "smoke", kappa = kp, tree = z1$tree,
                                            scale = sc1, t0 = round(z1$tree$Nnode * 0.35), seed = 1L,
                                            mcmc = 500L, burnin = 100L, thinning = 5L))
  sm <- parLapply(cl1, sj, one); stopCluster(cl1)
  stopifnot(all(vapply(sm, function(r) is.matrix(r[["par"]]), logical(1))))
  cat("смоук обоих плеч на воркере: OK\n")
  cl <- makeCluster(16L)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterEvalQ(cl, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) }); NULL })
  clusterExport(cl, c("rates_ps", "lik_ps", "one"))
  t0 <- Sys.time()
  res <- parLapply(cl, jobs, one)
  cat("прогон:", round(difftime(Sys.time(), t0, units = "mins"), 1), "мин\n")
  ess_bulk <- getFromNamespace(".ess_bulk", "bGMYC4")
  ess_tail <- getFromNamespace(".ess_tail", "bGMYC4")
  rhat_imp <- getFromNamespace(".rhat", "bGMYC4")
  VI <- getFromNamespace(".vi", "bGMYC4")
  cn <- c("py", "pc", "t", "logpost")
  gates <- list(); answers <- list(); all_ok <- TRUE
  for (i in seq_along(fids)) {
    fid <- fids[i]; tr <- fx[[fid]]$tree
    truth <- truth_from_labels(tr$tip.label)
    for (kp in c(1, Inf)) {
      idx <- which(vapply(jobs, function(j) j$fid == fid && j$kappa == kp, logical(1)))
      ch <- res[idx]
      P <- ch[[1]][["par"]]; stopifnot(ncol(P) == 4L)
      g_ok <- TRUE
      for (k in 1:4) {
        M <- do.call(cbind, lapply(ch, function(r) r[["par"]][, k]))
        eb <- ess_bulk(M); et <- ess_tail(M); rh <- rhat_imp(M)
        ok <- is.finite(eb) && eb >= 400 && is.finite(rh) && rh < 1.01
        if (k != 3L) ok <- ok && is.finite(et) && et >= 400
        g_ok <- g_ok && ok; all_ok <- all_ok && ok
        gates[[length(gates) + 1L]] <- data.frame(fid = fid, role = roles[i],
                                                  arm = ifelse(is.finite(kp), "k1", "inf"), param = cn[k],
                                                  ESS_bulk = round(eb, 1), ESS_tail = round(et, 1), Rhat = round(rh, 5), gate = ok)
      }
      chm <- structure(ch, class = "multibgmyc")
      p <- bgmyc.partitions(chm); m <- bgmyc.median(p)
      med <- p$partitions[m$row, ]; tv <- truth[p$tips]
      b <- bgmyc.ball(p, m, 0.95)
      answers[[length(answers) + 1L]] <- data.frame(fid = fid, role = roles[i],
                                                    arm = ifelse(is.finite(kp), "k1", "inf"), k_post = max(med),
                                                    F1 = round(pair_f1(tv, med), 4), VI_truth = round(VI(tv, med), 4),
                                                    r95 = round(b$radius, 4), median_mass = round(p$weights[m$row], 4),
                                                    U = p$n_unique, gates_ok = g_ok,
                                                    t_med = paste(vapply(ch, function(r) median(r[["par"]][, 3]), numeric(1)),
                                                                  collapse = "/"))
    }
  }
  gtab <- do.call(rbind, gates); atab <- do.call(rbind, answers)
  cat("\nВОРОТА (флаги):\n"); print(gtab[!gtab$gate, ], row.names = FALSE)
  cat("\nОТВЕТЫ:\n"); print(atab, row.names = FALSE, digits = 4)
  tr_tab <- do.call(rbind, lapply(seq_along(fids), function(i) {
    fid <- fids[i]
    f1k <- atab$F1[atab$fid == fid & atab$arm == "k1"]
    f1i <- atab$F1[atab$fid == fid & atab$arm == "inf"]
    row <- dd[dd$name == fid, ]
    data.frame(fid = fid, role = roles[i], safe = row$safe,
               d_profile = round(row$d, 4), d_post = round(f1k - f1i, 4),
               gap_inf = round(abs(f1i - row$F1_inf), 4), gap_k1 = round(abs(f1k - row$F1_k1), 4))
  }))
  cat("\nПЕРЕНОС:\n"); print(tr_tab, row.names = FALSE)
  safe_fids <- fids[roles %in% c("cure_strong", "cure_weak", "neutral_up", "neutral_eq")]
  no_dam <- !any(tr_tab$d_post[tr_tab$fid %in% safe_fids] <= -0.05)
  cures_ok <- all(tr_tab$d_post[tr_tab$role %in% c("cure_strong", "cure_weak")] > 0)
  big_gap <- any(tr_tab$gap_inf > 0.05 | tr_tab$gap_k1 > 0.05)
  cat("\nкритерии: ворота", all_ok, "| нет повреждений среди safe", no_dam,
      "| лечения сохранили знак", cures_ok, "\n")
  cat("зазоры >0.05 (флаг разбора):", big_gap, "\n")
  cat("ПЕРЕНОС ЧИСТЫЙ:", all_ok && no_dam && cures_ok, "\n")
  write.csv(gtab, file.path(SD, "bprobe_gates.csv"), row.names = FALSE)
  write.csv(atab, file.path(SD, "bprobe_answers.csv"), row.names = FALSE)
  write.csv(tr_tab, file.path(SD, "bprobe_transfer.csv"), row.names = FALSE)
  cat("\nСохранено: bprobe_gates/answers/transfer.csv, step_bprobe.txt\n")
}
main()