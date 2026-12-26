# ── B1: discovery-скан κ на замороженном w24 (180) ──────────────────────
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
run_fixture <- function(b) {
  tr <- b$tree; dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  truth <- truth_from_labels(tr$tip.label)
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  ks  <- vapply(tv, function(t) max(prow(t)), numeric(1))
  f1s <- vapply(tv, function(t) pair_f1(truth[pa$tips], prow(t)), numeric(1))
  io <- which.max(f1s); VI <- getFromNamespace(".vi", "bGMYC4")
  LO <- c(0, 0); HI <- c(1.5, 2); rows <- list()
  for (kp in c(0, 1, 10, Inf)) {
    sw <- function(idx, st) { p <- st; v <- rep(-Inf, length(tv))
    for (j in idx) { o <- optim(p, function(q) lik_ps(c(q[1], q[2], tv[j]), dp, kp),
                                method = "L-BFGS-B", lower = LO, upper = HI,
                                control = list(fnscale = -1, maxit = 200))
    p <- o$par; v[j] <- o$value }; v }
    prof <- pmax(sw(seq_along(tv), c(1, 1)), sw(rev(seq_along(tv)), c(0.2, 1.8)))
    im <- which.max(prof)
    rows[[length(rows) + 1L]] <- data.frame(
      name = b$name, S = b$S, kappa = kp,
      klabel = ifelse(is.finite(kp), as.character(kp), "Inf"),
      t_ml = tv[im], k_ml = ks[im], F1_ml = f1s[im], L_ml = prof[im],
      t_best = tv[io], k_best = ks[io], F1_best = f1s[io],
      dL_best = prof[im] - prof[io], VI_ml_oracle = VI(prow(tv[im]), prow(tv[io])))
  }
  do.call(rbind, rows)
}

main <- function() {
  con <- file(file.path(SD, "step_b1.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("B1:", format(Sys.time()), "| bGMYC4", as.character(packageVersion("bGMYC4")), "\n")
  fx <- readRDS(file.path(SD, "w24", "fixtures.rds"))
  md5 <- unname(tools::md5sum(file.path(SD, "w24", "fixtures.rds")))
  stopifnot(md5 == "fce867665d0c4e36171d8b20d7ec7e49", length(fx) == 180L)
  cat("freeze md5 OK:", md5, "| фикстур:", length(fx), "\n")
  bundles <- lapply(fx, function(z) list(name = z$name, S = z$S, tree = z$tree))
  
  b1 <- bundles[[1]]; tr <- b1$tree; dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  lik_pkg <- getFromNamespace("bgmyc.lik", "bGMYC4")
  set.seed(1L)
  P <- cbind(runif(20, 0, 1.5), runif(20, 0, 2), sample(tv, 20, TRUE))
  d_pt <- max(abs(vapply(seq_len(20), function(i)
    lik_pkg(P[i, ], dp) - lik_ps(P[i, ], dp, Inf), numeric(1))))
  cat("якорь поточечный max|Δ|:", d_pt, "\n"); stopifnot(d_pt <= 1e-10)
  swp <- function(idx, st, FUN) { p <- st; v <- rep(-Inf, length(tv))
  for (j in idx) { o <- optim(p, function(q) FUN(c(q[1], q[2], tv[j])),
                              method = "L-BFGS-B", lower = c(0, 0), upper = c(1.5, 2),
                              control = list(fnscale = -1, maxit = 200)); p <- o$par; v[j] <- o$value }; v }
  prof_pkg <- pmax(swp(seq_along(tv), c(1, 1), function(q) lik_pkg(q, dp)),
                   swp(rev(seq_along(tv)), c(0.2, 1.8), function(q) lik_pkg(q, dp)))
  prof_inf <- pmax(swp(seq_along(tv), c(1, 1), function(q) lik_ps(q, dp, Inf)),
                   swp(rev(seq_along(tv)), c(0.2, 1.8), function(q) lik_ps(q, dp, Inf)))
  d_pr <- max(abs(prof_pkg - prof_inf))
  cat("якорь профиль max|Δ|:", d_pr, "\n")
  stopifnot(d_pr <= 1e-8, which.max(prof_pkg) == which.max(prof_inf))
  
  cl1 <- makeCluster(1L)
  clusterEvalQ(cl1, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
    source("C:/GEN/bGMYC4/benchmarks/sim/fixture_lib.R"); NULL })
  clusterExport(cl1, c("rates_ps", "lik_ps", "run_fixture"))
  stopifnot(clusterEvalQ(cl1, exists("bgmyc.dataprep", where = asNamespace("bGMYC4")))[[1]])
  smoke_w <- parLapply(cl1, bundles[1], run_fixture)[[1]]; stopCluster(cl1)
  stopifnot(isTRUE(all.equal(smoke_w, run_fixture(bundles[[1]]), tolerance = 1e-10)))
  cat("смоук воркер ≡ мастер: OK\n")
  
  cl <- makeCluster(16L)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterEvalQ(cl, { suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
    source("C:/GEN/bGMYC4/benchmarks/sim/fixture_lib.R"); NULL })
  clusterExport(cl, c("rates_ps", "lik_ps", "run_fixture"))
  t0 <- Sys.time()
  res <- parLapply(cl, bundles, run_fixture)
  cat("скан:", round(difftime(Sys.time(), t0, units = "mins"), 1), "мин\n")
  tab <- do.call(rbind, res)
  stopifnot(nrow(tab) == 720L)
  fb <- tapply(tab$F1_best, tab$name, function(x) max(x) - min(x)); stopifnot(all(fb == 0))
  write.csv(tab, file.path(SD, "s24x_b1_kappa_scan.csv"), row.names = FALSE)
  
  order_k <- c("0", "1", "10", "Inf"); nm <- sort(unique(tab$name))
  M <- matrix(NA_real_, length(nm), 4, dimnames = list(nm, order_k))
  for (kl in order_k) { s <- tab[tab$klabel == kl, ]; M[s$name, kl] <- s$F1_ml }
  cat("\nсреднее F1_ml по κ:\n"); print(round(colMeans(M), 4))
  cat("медиана F1_ml по κ:\n"); print(round(apply(M, 2, median), 4))
  succ <- nm[M[, "Inf"] >= 0.95]
  cat("успехов ∞:", length(succ), "\n")
  if (length(succ) > 1) {
    set.seed(2L)
    for (kl in c("0", "1", "10")) {
      drops <- M[succ, kl] - M[succ, "Inf"]
      boot <- replicate(2000, mean(sample(drops, length(drops), TRUE)))
      cat(sprintf("цена на успехах κ=%s: %.4f [95%% bootstrap %.4f, %.4f]\n",
                  kl, mean(drops), quantile(boot, 0.025), quantile(boot, 0.975)))
    }
  }
  for (kl in c("0", "1", "10")) {
    d <- M[, kl] - M[, "Inf"]
    cat(sprintf("κ=%s: лечит %d/180, повреждает %d/180, средний Δ %.4f\n",
                kl, sum(d >= 0.05), sum(d <= -0.05), mean(d)))
  }
  cat("\nСохранено: s24x_b1_kappa_scan.csv, step_b1.txt\n")
}
main()