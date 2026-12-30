## ══ 1.1d (ред. 2) · VI-медиана против point@0.5 и свипа cutoff на S1a ══
## ЗАРАНЕЕ: эквивалентность признаём, если тождественных (median vs 0.5) >= 95%
## И 95% CI разницы F1 включает 0. Иначе методы разные — фиксируем где.
## 150 реплик (S=20/40/60 × 50), зёрна как в гейте 1.1b -> кросс-проверка.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
if (!exists("bgmyc.median", mode = "function")) stop("Установи ветку fast-lik")
out <- character(0); say <- function(...) { z <- paste0(...); cat(z, "\n"); out <<- c(out, z) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")),
    "; ape ", as.character(packageVersion("ape")))

CUTS <- c(0.05, 0.1, 0.2, 0.3, 0.5)
TAGS <- c("005", "01", "02", "03", "05")

run_one <- function(tr, sc, seed, m = 50000) { set.seed(seed)
  suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = m %/% 10,
                                   thinning = if (m >= 50000) 50 else 10, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
                                   t1 = 2, t2 = NULL, scale = sc, start = NULL, likelihood = bgmyc.lik_fast)) }
tune <- function(tr, sc0, seed) { sc <- sc0; sgn <- c(-1,-1,1); prev <- NULL; a <- NULL
for (i in 1:6) { a <- run_one(tr, sc, seed, 3000)$accept
if (!is.null(prev)) for (k in 1:3) if (abs(a[k]-.30) > abs(prev[k]-.30)) sgn[k] <- -sgn[k]
prev <- a; sc <- pmax(0.05, sc * exp(sgn * 2 * (a - .30))) }
list(scale = sc, accept = a) }
cl_point <- function(pe, sq) { v <- integer(length(sq)); names(v) <- sq
for (i in seq_along(pe)) v[pe[[i]]] <- i; stopifnot(all(v > 0L)); v }
min_term <- function(tr) { n <- ape::Ntip(tr); min(tr$edge.length[tr$edge[, 2] <= n]) }
tree_ok <- function(tr) {
  n <- ape::Ntip(tr); term <- tr$edge.length[tr$edge[, 2] <= n]
  all(is.finite(tr$edge.length)) && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
    length(term) == n && all(term > 0) }
make_fixture <- function(S, r) {
  for (k in 0:10) {
    sd <- 1000L*S + r + 100000L*k
    s <- sim_s1a(S, N = 601L, seed = sd, crown_mode = "shared", kappa = 0.5)
    if (tree_ok(s$tree)) return(list(s = s, seed = sd, k = k))
    say("  отбраковка S=", S, " r=", r, " k=", k, ": min терминальная = ",
        format(min_term(s$tree), digits = 3))
  }
  stop("Нет пригодной фикстуры S=", S, " r=", r) }
new_row <- function(S, r) {
  z <- list(S = S, r = r, ok = FALSE, err = "", nclust_median = NA_integer_,
            F1_median = NA_real_, n_unique = NA_integer_,
            thr_median = NA_real_, thr_mean = NA_real_, secs = NA_real_)
  for (tg in TAGS) {
    z[[paste0("nclust_", tg)]] <- NA_integer_
    z[[paste0("F1_", tg)]]     <- NA_real_
    z[[paste0("ARI_", tg)]]    <- NA_real_
    z[[paste0("VI_", tg)]]     <- NA_real_
    z[[paste0("same_", tg)]]   <- NA
  }
  z }

tc <- read.csv(file.path(SD, "tune_s1a.csv")); SC <- list()
for (S in c(20L, 40L, 60L)) {
  f1 <- make_fixture(S, 1L)
  sc0 <- as.numeric(tc[tc$S == S, c("scale1","scale2","scale3")])
  z <- tune(f1$s$tree, sc0, 2000L*S + 1L); SC[[as.character(S)]] <- z$scale
  say("настройка S=", S, ": scale ", paste(round(z$scale,3), collapse="/"),
      "; accept ", paste(round(z$accept,3), collapse="/"))
}
jobs <- list(); idx <- 0L
for (S in c(20L, 40L, 60L)) for (r in 1:50) {
  f <- make_fixture(S, r); idx <- idx + 1L
  jobs[[idx]] <- list(S = S, r = r, sc = SC[[as.character(S)]], tree = f$s$tree,
                      truth = f$s$truth, sim_seed = f$seed, k = f$k)
}
say("Фикстур: ", length(jobs))

one_rep <- function(job) {
  z <- new_row(job$S, job$r)
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    tr <- job$tree; tv <- job$truth[tr$tip.label]
    res <- run_one(tr, job$sc, 2000L*job$S + job$r)
    pm <- spec.probmat(res)
    p <- bgmyc.partitions(res); m <- bgmyc.median(p); med <- m$partition
    z$nclust_median <- m$n_clusters
    z$F1_median <- pair_f1(tv, med[names(tv)])
    z$n_unique <- p$n_unique
    z$thr_median <- median(res$par[, 3]); z$thr_mean <- mean(res$par[, 3])
    for (i in seq_along(CUTS)) {
      tg <- TAGS[i]
      cp <- cl_point(suppressWarnings(bgmyc.point(pm, CUTS[i])), rownames(pm))[names(med)]
      z[[paste0("nclust_", tg)]] <- length(unique(cp))
      z[[paste0("F1_", tg)]]     <- pair_f1(tv, cp[names(tv)])
      z[[paste0("ARI_", tg)]]    <- aricode::ARI(as.integer(med), as.integer(cp))
      z[[paste0("VI_", tg)]]     <- bGMYC4:::.vi(med, cp)
      z[[paste0("same_", tg)]]   <- identical(unname(med), unname(cp))
    }
    z$secs <- proc.time()[["elapsed"]] - t0; z$ok <- TRUE
  }, error = function(e) { z$err <<- conditionMessage(e) })
  as.data.frame(z)
}

say("Дымовой прогон 2 реплик...")
sm <- do.call(rbind, lapply(jobs[c(1, 100)], one_rep)); stopifnot(all(sm$ok))

## параллельный блок — ВНУТРИ функции, on.exit в правильной области видимости
run_parallel <- function(jobs, ncores = 16L, chunk = 50L) {
  cl <- parallel::makeCluster(ncores)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
  parallel::clusterExport(cl, c("pair_f1","cl_point","run_one","new_row","CUTS","TAGS"),
                          envir = globalenv())
  chunks <- split(seq_along(jobs), ceiling(seq_along(jobs)/chunk))
  res_all <- list(); t0 <- Sys.time()
  for (ci in seq_along(chunks)) {
    rr <- parallel::parLapplyLB(cl, jobs[chunks[[ci]]], one_rep)
    res_all[[ci]] <- do.call(rbind, rr)
    df0 <- do.call(rbind, res_all)
    write.csv(df0, file.path(SD, "s1_median_vs_cutoff.csv"), row.names = FALSE)
    say("чанк ", ci, "/", length(chunks), ": готово ", nrow(df0), "; ошибок ", sum(!df0$ok),
        "; прошло ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " мин")
  }
  do.call(rbind, res_all)
}
df <- run_parallel(jobs); ok <- df$ok

## кросс-проверка с гейтом 1.1b (те же зёрна)
g <- read.csv(file.path(SD, "s1_median_gate.csv"))
mg <- merge(df[ok, c("S","r","F1_median","F1_005")], g[, c("S","r","F1_median","F1_point")],
            by = c("S","r"), suffixes = c("_new","_gate"))
say("Кросс-проверка с гейтом: реплик ", nrow(mg),
    "; max|d| F1_median = ", format(max(abs(mg$F1_median_new - mg$F1_median_gate)), digits = 3),
    "; max|d| F1@0.05 = ", format(max(abs(mg$F1_005 - mg$F1_point)), digits = 3))

pm_ok <- (df$nclust_median[ok] == floor(df$thr_median[ok])) |
  (df$nclust_median[ok] == ceiling(df$thr_median[ok]))
say("Свойство медианного порога: ", sum(pm_ok), " из ", sum(ok))

same50 <- mean(df$same_05[ok]); d50 <- df$F1_median[ok] - df$F1_05[ok]
set.seed(20261207)
bm <- replicate(10000, mean(sample(d50, length(d50), replace = TRUE)))
ci <- quantile(bm, c(0.025, 0.975))
say("median vs point@0.5: тождественных ", round(100*same50, 1), " %",
    "; ARI медиана ", round(median(df$ARI_05[ok]), 4),
    "; VI медиана ", round(median(df$VI_05[ok]), 4), " нат")
say("F1 медианы: median ", round(median(df$F1_median[ok]), 4),
    "; point@0.5 ", round(median(df$F1_05[ok]), 4),
    "; среднее d ", round(mean(d50), 4),
    "; 95% CI [", round(ci[1], 4), ", ", round(ci[2], 4), "]")
say("лучше ", sum(d50 > 1e-9), "; хуже ", sum(d50 < -1e-9), "; ничьих ", sum(abs(d50) <= 1e-9))
same_any <- apply(df[ok, paste0("same_", TAGS), drop = FALSE], 1L, any)
say("Хотя бы один cutoff свипа воспроизводит медиану: ", round(100*mean(same_any), 1), " %")
for (i in seq_along(CUTS)) {
  tg <- TAGS[i]
  say("cutoff ", CUTS[i], ": кластеров ", median(df[[paste0("nclust_", tg)]][ok]),
      "; F1 ", round(median(df[[paste0("F1_", tg)]][ok]), 4),
      "; тождественных с медианой ", round(100*mean(df[[paste0("same_", tg)]][ok]), 1), " %",
      "; средний ARI ", round(mean(df[[paste0("ARI_", tg)]][ok]), 4))
}
for (S in c(20L, 40L, 60L))
  say("S=", S, ": среднее время реплики ", round(mean(df$secs[df$S == S & ok]), 1), " с")
equiv <- (same50 >= 0.95) && (ci[1] <= 0) && (ci[2] >= 0)
say("Заранее объявленное правило → ",
    if (equiv) "МЕТОДЫ ПРАКТИЧЕСКИ ЭКВИВАЛЕНТНЫ (переформулировать вклад)"
    else "МЕТОДЫ РАЗНЫЕ (фиксируем расхождения)")
writeLines(out, file.path(SD, "step13.txt"), useBytes = TRUE)
say("Готово. Лог: benchmarks/sim/step13.txt; таблица: s1_median_vs_cutoff.csv")