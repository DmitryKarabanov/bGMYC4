# ══ 2.3 PPC · дымок: S40_r2 ══
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
set.seed(2301)                      # зерно PPC, объявлено до прогона

FID <- "S40_r2"
ch  <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds"))))
tr  <- get_tree(ch)
dp  <- bGMYC4::bgmyc.dataprep(tr)
x   <- dp$internod; NN <- length(x)
stopifnot(NN == ape::Ntip(tr) - 1L, all(x > 0))
par <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
cat("выборок:", nrow(par), "; интервалов:", NN, "\n")

# ставки — дословно по bgmyc.lik, но с разложением b = b_c + b_y
rates <- function(params, data) {
  ti <- as.integer(params[3]); n <- data$n[[ti]]
  mat <- data$list.i.mat[[ti]]; s <- data$list.s.nod[[ti]]; xx <- data$internod
  p <- c(rep(params[2], n), params[1])
  mp <- mat^p; mp[mat == 0] <- 0
  idx <- seq_len(n)                       # НЕ 1:n (при n=0 даёт c(1,0))
  dc <- sum(mp[idx, , drop = FALSE] %*% xx); dy <- sum(mp[n + 1, ] %*% xx)
  if (dc <= 0 || dy <= 0) return(NULL)
  Ec <- sum(s[idx, , drop = FALSE]); Ey <- sum(s[n + 1, ])
  lc <- Ec / dc; ly <- Ey / dy
  bc <- as.numeric(t(mp[idx, , drop = FALSE]) %*% rep(lc, n))
  by <- as.numeric(mp[n + 1, ] * ly)
  list(b = bc + by, bc = bc, by = by, Ec = Ec, Ey = Ey, n = n, ti = ti)
}
Tstat <- function(v, bc, by) {
  sc <- sum(v * bc); sy <- sum(v * by)
  c(T1 = var(log(v)), T2 = mean(v) / median(v), T3 = sc / (sc + sy), T4 = max(v))
}

M <- nrow(par)
obs <- rep <- matrix(NA_real_, M, 4, dimnames = list(NULL, c("T1","T2","T3","T4")))
inv <- numeric(M); kept <- 0L
for (i in seq_len(M)) {
  r <- rates(par[i, ], dp); if (is.null(r)) next
  inv[i] <- sum(r$b * x)                  # инвариант 2.0: должен быть NN
  kept <- kept + 1L
  obs[i, ] <- Tstat(x, r$bc, r$by)
  xr <- stats::rexp(NN, rate = r$b)
  rep[i, ] <- Tstat(xr, r$bc, r$by)
}
ok <- complete.cases(obs) & complete.cases(rep)
cat("годных выборок:", sum(ok), "из", M, "\n")
cat("инвариант sum(b*x): max|откл от", NN, "| =", max(abs(inv[ok] - NN)), "\n")
stopifnot(max(abs(inv[ok] - NN)) < 1e-8)

res <- data.frame(stat = colnames(obs),
                  T_obs = colMeans(obs[ok, , drop = FALSE]),
                  T_rep = colMeans(rep[ok, , drop = FALSE]),
                  sd_rep = apply(rep[ok, , drop = FALSE], 2, sd),
                  p_ge = colMeans(rep[ok, , drop = FALSE] >= obs[ok, , drop = FALSE]),
                  p_le = colMeans(rep[ok, , drop = FALSE] <= obs[ok, , drop = FALSE]))
res$p_B <- pmin(1, 2 * pmin(res$p_ge, res$p_le))
res$z <- (res$T_obs - res$T_rep) / res$sd_rep
res$flag <- res$p_B < 0.01 | res$p_B > 0.99
print(res, row.names = FALSE, digits = 4)
cat("ВЕРДИКТ:", if (any(res$flag)) "ФЛАГ" else "адекватна", "\n")