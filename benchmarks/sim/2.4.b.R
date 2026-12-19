# Этап 1
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
lik <- getFromNamespace("bgmyc.lik", "bGMYC4")
ch <- unwrap_chains(readRDS(file.path(SD, "m22e", "local_MCC_220_py1.5_pc2.0.rds")))
r1 <- ch[[1]]; tr <- r1[["tree"]]
dp <- bGMYC4::bgmyc.dataprep(tr); NN <- tr$Nnode; tv <- 2:NN; x <- dp$internod
cat("типсов:", ape::Ntip(tr), "; порогов:", length(tv),
    "; нулей:", sum(x == 0), "; отрицательных:", sum(x < 0), "\n")
stopifnot(all(x >= 0))
mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                            class = "singlebgmyc")
stopifnot(identical(bgmyc.partitions(r1)$partitions,
                    bgmyc.partitions(mk(r1[["par"]]))$partitions))
pa  <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
kof <- function(t) max(pa$partitions[map[[as.character(t)]], ])
P  <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
ii <- unique(round(seq(1, nrow(P), length.out = 300)))
ll <- vapply(ii, function(i) lik(P[i, 1:3], dp), numeric(1))
d  <- P[ii, 4] - ll
cat("logpost-logL:", d[1], " sd", sd(d),
    "; ожидаем", -(log(1.5) + log(2) + log(NN - 2)), "\n")
stopifnot(sd(d) < 1e-8)
LO <- c(0, 0); HI <- c(1.5, 2)
sweep <- function(idx, start) {
  p <- start; v <- rep(-Inf, length(tv)); pp <- matrix(NA_real_, length(tv), 2)
  for (i in idx) {
    o <- optim(p, function(q) lik(c(q[1], q[2], tv[i]), dp), method = "L-BFGS-B",
               lower = LO, upper = HI, control = list(fnscale = -1, maxit = 200))
    p <- o$par; v[i] <- o$value; pp[i, ] <- o$par
  }
  list(v = v, pp = pp)
}
a <- sweep(seq_along(tv), c(1, 1)); b <- sweep(rev(seq_along(tv)), c(0.2, 1.8))
prof <- pmax(a$v, b$v)
pars <- a$pp; tk <- a$v >= b$v; pars[!tk, ] <- b$pp[!tk, , drop = FALSE]
g <- min(prof[match(P[ii, 3], tv)] - ll)
cat("страж профиль>=цепь: мин запас", g, "\n"); stopifnot(g > -1e-6)
im <- which.max(prof); tm <- as.integer(round(median(P[, 3])))
pl <- which(prof >= prof[im] - 2)
cat(sprintf("ML:      t=%d k=%d L=%.3f (py=%.3f pc=%.3f)\n",
            tv[im], kof(tv[im]), prof[im], pars[im,1], pars[im,2]))
cat(sprintf("медиана: t=%d k=%d L=%.3f | dL=%.3f нат\n",
            tm, kof(tm), prof[match(tm, tv)], prof[im] - prof[match(tm, tv)]))
cat(sprintf("плато dL<=2: %d порогов из %d; k от %d до %d\n",
            length(pl), length(tv), min(vapply(tv[pl], kof, numeric(1))),
            max(vapply(tv[pl], kof, numeric(1)))))
o <- order(prof, decreasing = TRUE)[1:8]
third <- vapply(o, function(i) optim(c(1.4, 0.3),
                                     function(q) lik(c(q[1], q[2], tv[i]), dp), method = "L-BFGS-B",
                                     lower = LO, upper = HI, control = list(fnscale = -1, maxit = 200))$value, numeric(1))
cat("третий старт топ-8: макс улучшение", max(third - prof[o]), "\n")
cat("расхождение проходов >1e-6:", sum(abs(a$v - b$v) > 1e-6), "из", length(tv), "\n")
cat("── плато S1a для сравнения ──\n")
for (f in c("S20_r1","S20_r2","S40_r1","S40_r2","S60_r1","S60_r2")) {
  z <- readRDS(file.path(SD, paste0("s24i_fix_", f, ".rds")))
  cat(sprintf("  %s: %d из %d\n", f, sum(z$prof >= max(z$prof) - 2), length(z$prof)))
}
saveRDS(list(prof = prof, pars = pars, tv = tv),
        file.path(SD, "local_s24b_MCC220_profile.rds"))


## Этап 2
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
lik <- getFromNamespace("bgmyc.lik", "bGMYC4")
tree_ok <- function(tr) { n <- ape::Ntip(tr); te <- tr$edge.length[tr$edge[, 2] <= n]
all(is.finite(tr$edge.length)) && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
  length(te) == n && all(te > 0) }
LO <- c(0, 0); HI <- c(1.5, 2)
for (N in c(220L, 601L)) {
  s <- NULL; su <- NA_integer_
  for (j in 0:10) { sd0 <- 40000L + N + 1000L * j
  cd <- sim_s1a(40L, N = N, seed = sd0)
  if (tree_ok(cd$tree)) { s <- cd; su <- sd0; break } }
  stopifnot(!is.null(s))
  tr <- s$tree; dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  truth <- truth_from_labels(tr$tip.label)
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  kof <- function(t) max(prow(t))
  f1of <- function(t) pair_f1(truth[pa$tips], prow(t))
  sweep <- function(idx, start) {
    p <- start; v <- rep(-Inf, length(tv))
    for (i in idx) { o <- optim(p, function(q) lik(c(q[1], q[2], tv[i]), dp),
                                method = "L-BFGS-B", lower = LO, upper = HI,
                                control = list(fnscale = -1, maxit = 200))
    p <- o$par; v[i] <- o$value }
    v }
  prof <- pmax(sweep(seq_along(tv), c(1, 1)), sweep(rev(seq_along(tv)), c(0.2, 1.8)))
  im <- which.max(prof); io <- which.max(vapply(tv, f1of, numeric(1)))
  pl <- which(prof >= prof[im] - 2); kp <- vapply(tv[pl], kof, numeric(1))
  cat(sprintf("N=%d seed=%d: плато %d/%d (%.1f%%), k %d..%d | ML k=%d F1=%.4f | лучший F1=%.4f | dL_best=%.2f\n",
              N, su, length(pl), length(tv), 100*length(pl)/length(tv), min(kp), max(kp),
              kof(tv[im]), f1of(tv[im]), f1of(tv[io]), prof[im] - prof[io]))
}

# Этап 3
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
lik <- getFromNamespace("bgmyc.lik", "bGMYC4")
tree_ok <- function(tr) { n <- ape::Ntip(tr); te <- tr$edge.length[tr$edge[, 2] <= n]
all(is.finite(tr$edge.length)) && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
  length(te) == n && all(te > 0) }
LO <- c(0, 0); HI <- c(1.5, 2); rows <- list(); ir <- 0L
for (N in c(220L, 601L)) for (j in 0:4) {
  s <- NULL; su <- NA_integer_
  for (k in 0:10) { sd0 <- 40000L + N + 1000L*j + 100000L*k
  cd <- sim_s1a(40L, N = N, seed = sd0)
  if (tree_ok(cd$tree)) { s <- cd; su <- sd0; break } }
  if (is.null(s)) { cat("нет годной фикстуры N=", N, " j=", j, "\n"); next }
  tr <- s$tree; dp <- bGMYC4::bgmyc.dataprep(tr); tv <- 2:tr$Nnode
  truth <- truth_from_labels(tr$tip.label)
  mk <- function(P) structure(list(tree = tr, par = P, mrca = dp$mrca.nodes),
                              class = "singlebgmyc")
  pa <- bgmyc.partitions(mk(cbind(1, 1, tv, 0)))
  map <- setNames(pa$provenance$row, as.character(pa$provenance$threshold))
  prow <- function(t) pa$partitions[map[[as.character(t)]], ]
  kof <- function(t) max(prow(t))
  f1of <- function(t) pair_f1(truth[pa$tips], prow(t))
  sweep <- function(idx, start) { p <- start; v <- rep(-Inf, length(tv))
  for (i in idx) { o <- optim(p, function(q) lik(c(q[1], q[2], tv[i]), dp),
                              method = "L-BFGS-B", lower = LO, upper = HI,
                              control = list(fnscale = -1, maxit = 200))
  p <- o$par; v[i] <- o$value }; v }
  prof <- pmax(sweep(seq_along(tv), c(1, 1)), sweep(rev(seq_along(tv)), c(0.2, 1.8)))
  f1s <- vapply(tv, f1of, numeric(1))
  im <- which.max(prof); io <- which.max(f1s)
  pl <- which(prof >= prof[im] - 2); kp <- vapply(tv[pl], kof, numeric(1))
  ir <- ir + 1L
  rows[[ir]] <- data.frame(N = N, seed = su, plateau = length(pl), n_thr = length(tv),
                           pct = 100*length(pl)/length(tv), k_lo = min(kp), k_hi = max(kp),
                           k_ml = kof(tv[im]), F1_ml = f1s[im], k_best = kof(tv[io]), F1_best = f1s[io],
                           dL_best = prof[im] - prof[io], max_abund = s$diag$max_abund,
                           n_overlap = s$diag$n_overlap)
  cat(sprintf("N=%d seed=%d: плато %.1f%% | ML k=%d F1=%.4f | лучший k=%d F1=%.4f | dL=%.2f | max_abund=%d\n",
              N, su, 100*length(pl)/length(tv), kof(tv[im]), f1s[im],
              kof(tv[io]), f1s[io], prof[im] - prof[io], s$diag$max_abund))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(SD, "s24b_size_control.csv"), row.names = FALSE)
print(tab, row.names = FALSE, digits = 4)

