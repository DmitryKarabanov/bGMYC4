# ══ 2.3 PPC · все шесть фикстур S1a ══
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))

SEED <- 2301L
FIX  <- c("S20_r1","S20_r2","S40_r1","S40_r2","S60_r1","S60_r2")
LOG <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); LOG <<- c(LOG, s) }

rates <- function(params, data) {
  ti <- as.integer(params[3]); n <- data$n[[ti]]
  mat <- data$list.i.mat[[ti]]; s <- data$list.s.nod[[ti]]; xx <- data$internod
  p <- c(rep(params[2], n), params[1])
  mp <- mat^p; mp[mat == 0] <- 0
  idx <- seq_len(n)
  dc <- sum(mp[idx, , drop = FALSE] %*% xx); dy <- sum(mp[n + 1, ] %*% xx)
  if (dc <= 0 || dy <= 0) return(NULL)
  lc <- sum(s[idx, , drop = FALSE]) / dc; ly <- sum(s[n + 1, ]) / dy
  bc <- as.numeric(t(mp[idx, , drop = FALSE]) %*% rep(lc, n))
  by <- as.numeric(mp[n + 1, ] * ly)
  list(b = bc + by, bc = bc, by = by)
}
Tstat <- function(v, bc, by) {
  sc <- sum(v * bc); sy <- sum(v * by)
  c(T1 = var(log(v)), T2 = mean(v)/median(v), T3 = sc/(sc+sy), T4 = max(v))
}

rows <- list()
for (k in seq_along(FIX)) {
  fid <- FIX[k]
  set.seed(SEED)
  ch <- unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", fid, ".rds"))))
  tr <- get_tree(ch); dp <- bGMYC4::bgmyc.dataprep(tr)
  x <- dp$internod; NN <- length(x)
  stopifnot(NN == ape::Ntip(tr) - 1L, all(x >= 0))   # отрицательных быть не должно
  keep <- which(x > 0)                               # нули клампинга исключаем
  nz <- NN - length(keep); xo <- x[keep]
  par <- do.call(rbind, lapply(ch, function(r) r[["par"]]))
  M <- nrow(par)
  obs <- rep <- matrix(NA_real_, M, 4, dimnames = list(NULL, c("T1","T2","T3","T4")))
  inv <- numeric(M)
  for (i in seq_len(M)) {
    r <- rates(par[i, ], dp); if (is.null(r)) next
    inv[i] <- sum(r$b * x)                           # инвариант на ПОЛНОМ векторе
    bc <- r$bc[keep]; by <- r$by[keep]
    obs[i, ] <- Tstat(xo, bc, by)
    xr <- stats::rexp(NN, rate = r$b)[keep]            # поток RNG как в дымке
    rep[i, ] <- Tstat(xr, bc, by)
  }
  ok <- complete.cases(obs) & complete.cases(rep)
  stopifnot(max(abs(inv[ok] - NN)) < 1e-8)
  R <- rep[ok, , drop = FALSE]; O <- obs[ok, , drop = FALSE]
  res <- data.frame(fixture = fid, stat = colnames(O),
                    T_obs = colMeans(O), T_rep = colMeans(R), sd_rep = apply(R, 2, sd),
                    p_B = pmin(1, 2 * pmin(colMeans(R >= O), colMeans(R <= O))),
                    z = (colMeans(O) - colMeans(R)) / apply(R, 2, sd),
                    n_ok = sum(ok), n_zero = nz, max_inv_dev = max(abs(inv[ok] - NN)))
  res$flag <- res$p_B < 0.01 | res$p_B > 0.99
  say(sprintf("%s: n=%d, нулей исключено %d, инвариант %.2e, ВЕРДИКТ %s", fid, sum(ok),
              nz, res$max_inv_dev[1], if (any(res$flag)) "ФЛАГ" else "адекватна"))
  say(paste(capture.output(print(res[, c("stat","T_obs","T_rep","p_B","z","flag")],
                                 row.names = FALSE, digits = 4)), collapse = "\n"))
  rows[[k]] <- res
}
tab <- do.call(rbind, rows)

# регрессионный якорь: S40_r2 обязана совпасть с дымком
sm <- data.frame(stat = c("T1","T2","T3","T4"), p_B = c(0.52111, 0.48611, 0.09056, 0.94500))
got <- tab[tab$fixture == "S40_r2", c("stat","p_B")]
d <- max(abs(got$p_B - sm$p_B[match(got$stat, sm$stat)]))
say(sprintf("Якорь дымка S40_r2: max|dp_B| = %.3g %s", d,
            if (d < 1e-4) "OK" else "РАЗОШЁЛСЯ — разобраться"))

write.csv(tab, file.path(SD, "s23_ppc.csv"), row.names = FALSE)
writeLines(LOG, file.path(SD, "step23_ppc.txt"), useBytes = TRUE)
say("Сохранено: s23_ppc.csv, step23_ppc.txt")