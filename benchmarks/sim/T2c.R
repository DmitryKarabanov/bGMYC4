# ── T2c: ворота κ=∞ на 3 свежих v24-фикстурах (предрегистрировано) ──────
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape); library(parallel) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

one <- function(job) {
  set.seed(job$seed)
  bgmyc.singlephy(job$tree, mcmc = 200000, burnin = 20000, thinning = 50,
                  py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                  scale = job$scale, start = c(1, 1, job$t0))
}

main <- function() {
  con <- file(file.path(SD, "step_t2c.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("T2c:", format(Sys.time()), "| bGMYC4", as.character(packageVersion("bGMYC4")), "\n")
  fx <- readRDS(file.path(SD, "v24", "fixtures.rds"))
  stopifnot(unname(tools::md5sum(file.path(SD, "v24", "fixtures.rds"))) ==
              "c39593adcbf058b42bdf5f285dccdef9")
  fids <- c("v24_S20_r17", "v24_S20_r05", "v24_S20_r15")
  tc <- read.csv(file.path(SD, "tune_s1a.csv"))
  jobs <- list()
  for (fid in fids) {
    z <- fx[[fid]]; tr <- z$tree; NN <- tr$Nnode
    sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
    t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
    for (j in 1:4)
      jobs[[length(jobs) + 1L]] <- list(fid = fid, tree = tr, scale = sc,
                                        t0 = t0s[j], seed = 2400L + j)
  }
  cl1 <- makeCluster(1L)
  clusterEvalQ(cl1, { suppressPackageStartupMessages(library(bGMYC4)); NULL })
  stopifnot(clusterEvalQ(cl1, exists("bgmyc.singlephy", where = asNamespace("bGMYC4")))[[1]])
  stopCluster(cl1)
  cl <- makeCluster(12L)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterEvalQ(cl, { suppressPackageStartupMessages(library(bGMYC4)); NULL })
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
  for (fid in fids) {
    idx <- which(vapply(jobs, function(j) j$fid == fid, logical(1)))
    ch <- res[idx]; tr <- fx[[fid]]$tree
    P <- ch[[1]][["par"]]; stopifnot(ncol(P) == 4L)
    cat("\n==", fid, "== цепей:", length(ch), "| n/цепь:", nrow(P), "\n")
    for (k in 1:4) {
      M <- do.call(cbind, lapply(ch, function(r) r[["par"]][, k]))
      eb <- ess_bulk(M); et <- ess_tail(M); rh <- rhat_imp(M)
      ok <- is.finite(eb) && eb >= 400 && is.finite(rh) && rh < 1.01
      if (k != 3L) ok <- ok && is.finite(et) && et >= 400
      all_ok <- all_ok && ok
      gates[[length(gates) + 1L]] <- data.frame(fixture = fid, param = cn[k],
                                                ESS_bulk = round(eb, 1), ESS_tail = round(et, 1), Rhat = round(rh, 5), gate = ok)
    }
    dp <- bgmyc.dataprep(tr); tv <- 2:tr$Nnode
    mk <- function(PP) structure(list(tree = tr, par = PP, mrca = dp$mrca.nodes),
                                 class = "singlebgmyc")
    pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
    map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
    prow <- function(t) pa$partitions[map[[as.character(t)]], ]
    truth <- truth_from_labels(tr$tip.label)
    f1s <- vapply(tv, function(t) pair_f1(truth[pa$tips], prow(t)), numeric(1))
    orc <- setNames(pa$partitions[which.max(f1s), ], pa$tips)
    chm <- structure(ch, class = "multibgmyc")
    p <- bgmyc.partitions(chm); m <- bgmyc.median(p)
    med <- p$partitions[m$row, ]; tvv <- truth[p$tips]; oc <- orc[p$tips]
    b <- bgmyc.ball(p, m, 0.95)
    answers[[length(answers) + 1L]] <- data.frame(
      fixture = fid, k_post = max(med), F1 = round(pair_f1(tvv, med), 4),
      VI_truth = round(VI(tvv, med), 4), VI_oracle = round(VI(med, oc), 4),
      r95 = round(b$radius, 4), median_mass = round(p$weights[m$row], 4),
      U = p$n_unique, orc_in_ball = VI(med, oc) <= b$radius,
      t_med = paste(sapply(ch, function(r) median(r[["par"]][, 3])), collapse = "/"))
  }
  gtab <- do.call(rbind, gates); atab <- do.call(rbind, answers)
  cat("\nВОРОТА:\n"); print(gtab, row.names = FALSE, digits = 5)
  cat("\nФлаги:\n"); print(gtab[!gtab$gate, ], row.names = FALSE)
  cat("\nОТВЕТЫ (описательно, не ворота):\n"); print(atab, row.names = FALSE, digits = 4)
  cat("\nВСЕ ВОРОТА ПРОЙДЕНЫ:", all_ok, "\n")
  write.csv(gtab, file.path(SD, "t2c_gates.csv"), row.names = FALSE)
  write.csv(atab, file.path(SD, "t2c_answers.csv"), row.names = FALSE)
  cat("Сохранено: t2c_gates.csv, t2c_answers.csv, step_t2c.txt\n")
}
main()