SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape); library(parallel) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
VI <- getFromNamespace(".vi", "bGMYC4")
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
rhat_basic <- function(mat) {
  n <- nrow(mat); cm <- colMeans(mat); gm <- mean(cm)
  B <- n * stats::var(cm); W <- mean(apply(mat, 2, stats::var))
  sqrt(((n - 1)/n * W + B/n) / W)
}
tc  <- read.csv(file.path(SD, "tune_s1a.csv"))
ORC <- readRDS(file.path(SD, "s23_oracle_partitions.rds"))
S_of      <- c(S20_r1 = 20L, S40_r1 = 40L)
seed_base <- c(S20_r1 = 2600L, S40_r1 = 2700L)
metrics <- function(ch, truth, orcpart) {
  p <- bgmyc.partitions(ch); m <- bgmyc.median(p)
  med <- p$partitions[m$row, ]; tv <- truth[p$tips]; orc <- orcpart[p$tips]
  b <- bgmyc.ball(p, m, 0.95)
  key <- function(r) paste(r, collapse = ",")
  rw <- match(key(orc), apply(p$partitions, 1, key))
  st <- if (is.na(rw)) "нет в апостериоре" else if (b$inside[rw]) "ВНУТРИ шара" else "вне шара"
  data.frame(k_post = max(med), F1_truth = pair_f1(tv, med), VI_truth = VI(tv, med),
             VI_oracle = VI(med, orc), r95 = b$radius, median_mass = p$weights[m$row],
             U = p$n_unique, oracle = st)
}
for (FID in names(S_of)) {
  Sval <- S_of[[FID]]
  tr <- get_tree(unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds")))))
  NN <- tr$Nnode; truth <- truth_from_labels(tr$tip.label)
  sc <- as.numeric(tc[tc$S == Sval, c("scale1", "scale2", "scale3")])
  t0s <- round(NN * c(0.10, 0.35, 0.65, 0.90))
  one <- function(job) {
    set.seed(job$seed)
    lk <- function(p, d) lik_ps(p, d, job$kappa)
    bgmyc.singlephy(tr, mcmc = 200000, burnin = 20000, thinning = 50,
                    py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                    scale = sc, start = c(1, 1, job$t0), likelihood = lk)
  }
  jobs <- lapply(1:4, function(j) list(kappa = 0, t0 = t0s[j], seed = seed_base[[FID]] + j))
  cl <- parallel::makeCluster(4L)
  parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(bGMYC4)); NULL })
  parallel::clusterExport(cl, c("rates_ps", "lik_ps", "tr", "sc"), envir = globalenv())
  res0 <- parallel::parLapply(cl, jobs, one)
  parallel::stopCluster(cl)
  saveRDS(res0, file.path(SD, paste0("local_s24f_chains_", FID, "_k0_200k.rds")))
  ess0 <- sapply(res0, function(r) mcmcse::ess(r[["par"]][, 3]))
  rh0  <- rhat_basic(do.call(cbind, lapply(res0, function(r) r[["par"]][, 3])))
  tm0  <- sapply(res0, function(r) median(r[["par"]][, 3]))
  cat("\n══ ", FID, " ══\n", sep = "")
  cat("κ=0 @200k: t_med ", paste(tm0, collapse = "/"),
      " | ESS_th ", paste(round(ess0), collapse = "/"),
      " | Rhat_t ", round(rh0, 4), "\n", sep = "")
  cat(if (all(ess0 >= 400) && rh0 < 1.01) "ВОРОТА ПРОЙДЕНЫ\n" else "ВОРОТА НЕ ПРОЙДЕНЫ — к настройке scale\n")
  m0 <- metrics(structure(res0, class = "multibgmyc"), truth, ORC[[FID]][["partition"]])
  refINF <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds"))))
  mI <- metrics(refINF, truth, ORC[[FID]][["partition"]])
  tab <- rbind(cbind(arm = "Inf@50k(m21e)", mI), cbind(arm = "0@200k", m0))
  cat("оракул: k =", max(ORC[[FID]][["partition"]]), "\n")
  print(tab, row.names = FALSE, digits = 4)
}