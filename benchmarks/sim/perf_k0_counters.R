## К0 шаг 2 (исправлено): лог вызовов в окружении + симуляция H4
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

FID <- "S40_r2"; M <- 50000
tr <- get_tree(unwrap_chains(readRDS(file.path(SD, "m21e", paste0("chains_", FID, ".rds")))))
tc <- read.csv(file.path(SD, "tune_s1a.csv"))
sc <- as.numeric(unlist(tc[tc[["S"]] == 40, c("scale1", "scale2", "scale3")], use.names = FALSE))
NN <- tr$Nnode; t0 <- round(NN * 0.35)
dat <- bgmyc.dataprep(tr)

## Профиль порогов точно по логике .fast_build (.FAST_CAP = 10)
CAP <- 10L
n_by_t <- integer(NN); L_by_t <- integer(NN); fb_by_t <- logical(NN)
for (ti in seq(2, NN)) {
  n <- dat$n[[ti]]; n_by_t[ti] <- n
  if (n < 1L) { fb_by_t[ti] <- TRUE; next }
  blk <- dat$list.i.mat[[ti]][seq_len(n), , drop = FALSE]
  L <- length(unique(as.vector(blk))); L_by_t[ti] <- L
  fb_by_t[ti] <- (L > CAP * n)
}

## Лог вызовов: матрица ЖИВЁТ В ОКРУЖЕНИИ (мутация на месте)
env <- new.env(parent = emptyenv())
env$k <- 0L
env$LOG <- matrix(NA_real_, nrow = 3L * M, ncol = 3L)
lk <- function(p, d) {
  env$k <- env$k + 1L
  env$LOG[env$k, ] <- p[1:3]
  bgmyc.lik_fast(p, d)
}
set.seed(42)
tm <- system.time(res <- suppressMessages(bgmyc.gibbs(dat, m = M, burnin = 5000, thinning = 50,
                                                      py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NN,
                                                      scale = sc, start = c(1, 1, t0), likelihood = lk, prior = bgmyc.prior)))[["elapsed"]]
LOG <- env$LOG[seq_len(env$k), , drop = FALSE]
stopifnot(!anyNA(LOG))                     # страж: лог обязан быть полным
tt <- as.integer(LOG[, 3]); is_fb <- fb_by_t[tt]

cat("вызовов:", nrow(LOG), "| время:", round(tm, 1), "s\n")
cat("уникальных порогов:", length(unique(tt)),
    "| table-hit:", round(1 - length(unique(tt)) / nrow(LOG), 3), "\n")
cat("fallback всего:", round(mean(is_fb), 3),
    "| n=0:", round(mean(is_fb & n_by_t[tt] < 1), 3),
    "| по капу:", round(mean(is_fb & n_by_t[tt] >= 1), 3), "\n")
cat("порог t квантили 5/50/95%:", quantile(tt, c(.05, .5, .95)), "\n")
ok <- LOG[!is_fb, , drop = FALSE]; tok <- tt[!is_fb]
cat("быстрых вызовов:", nrow(ok),
    "| медиана n:", median(n_by_t[tok]), "| медиана L:", median(L_by_t[tok]), "\n")

## Офлайн-симуляция H4: single-slot против two-slot LRU
sim <- function(tvec, key, slots) {
  if (length(tvec) == 0L) return(NA_real_)
  last <- vector("list", NN); hits <- 0L
  for (i in seq_along(tvec)) {
    ti <- tvec[i]; v <- key[i]; cur <- last[[ti]]
    if (!is.null(cur) && v %in% cur) hits <- hits + 1L
    last[[ti]] <- head(c(v, cur[cur != v]), slots)
  }
  hits / length(tvec)
}
cs1 <- sim(tok, ok[, 2], 1); cs2 <- sim(tok, ok[, 2], 2)
ls1 <- sim(tok, ok[, 1], 1); ls2 <- sim(tok, ok[, 1], 2)
cat("H4 cs   single:", round(cs1, 3), "| two-slot:", round(cs2, 3), "\n")
cat("H4 last single:", round(ls1, 3), "| two-slot:", round(ls2, 3), "\n")

saveRDS(list(fid = FID, calls = nrow(LOG), unique_t = length(unique(tt)),
             fb_frac = mean(is_fb), n_by_t = n_by_t, L_by_t = L_by_t,
             cs_single = cs1, cs_two = cs2, last_single = ls1, last_two = ls2,
             LOG = LOG),
        file.path(SD, "local_perf_k0_counters_s40r2.rds"))
cat("Сохранено: local_perf_k0_counters_s40r2.rds\n")