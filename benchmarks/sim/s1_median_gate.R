## ══ 1.1b (ред. 2) · Гейт VI-медианы: 510 реплик S1a (shared) ══
## ЗАРАНЕЕ (после прогона не меняется):
##  порог неухудшения: нижняя граница 95% CI разницы F1(median) − F1(point@0.05) >= −0.01
##  бутстреп 10000, зерно 20261207
##  фикстуры: sim_s1a shared, kappa 0.5, N 601, 25% синглтонов, sigma 1.2
##  фильтр пригодности: ультраметричность, бинарность, терминальные ветви > 0.
##    Отбраковка -> детерминированный перебор seed = 1000*S + r + 100000*k, k = 0..10.
##    Фильтр смотрит только на структуру дерева, не результаты -> без смещения.
##  цепь: mcmc 50000 / burnin 5000 / thinning 50, seed 2000*S + r, lik_fast
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
if (!exists("bgmyc.median", mode = "function")) stop("Установи ветку fast-lik")
out <- character(0); say <- function(...) { z <- paste0(...); cat(z, "\n"); out <<- c(out, z) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")),
    "; ape ", as.character(packageVersion("ape")))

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

tc <- read.csv(file.path(SD, "tune_s1a.csv"))
SC <- list()
for (S in c(20L, 40L, 60L)) {
  f1 <- make_fixture(S, 1L)
  sc0 <- as.numeric(tc[tc$S == S, c("scale1","scale2","scale3")])
  z <- tune(f1$s$tree, sc0, 2000L*S + 1L)
  SC[[as.character(S)]] <- z$scale
  say("настройка S=", S, ": scale ", paste(round(z$scale,3), collapse="/"),
      "; accept ", paste(round(z$accept,3), collapse="/"))
}

jobs <- list(); idx <- 0L
for (S in c(20L, 40L, 60L)) for (r in 1:170) {
  f <- make_fixture(S, r); idx <- idx + 1L
  jobs[[idx]] <- list(S = S, r = r, sc = SC[[as.character(S)]], tree = f$s$tree,
                      truth = f$s$truth, sim_seed = f$seed, k = f$k)
}
say("Фикстур: ", length(jobs), "; с перебором (k>0): ",
    sum(vapply(jobs, function(j) j$k, integer(1)) > 0))

one_rep <- function(job) {
  tryCatch({
    tr <- job$tree; tv <- job$truth[tr$tip.label]
    res <- run_one(tr, job$sc, 2000L*job$S + job$r)
    pm <- spec.probmat(res)
    cp <- cl_point(suppressWarnings(bgmyc.point(pm, 0.05)), rownames(pm))
    p <- bgmyc.partitions(res); m <- bgmyc.median(p)
    fp <- pair_f1(tv, cp[names(tv)]); fm <- pair_f1(tv, m$partition[names(tv)])
    data.frame(S = job$S, r = job$r, ok = TRUE, err = "", F1_point = fp, F1_median = fm,
               d = fm - fp, nclust_point = length(unique(cp)), nclust_median = m$n_clusters,
               n_unique = p$n_unique, exact = m$exact, thr_mean = mean(res$par[, 3]),
               acc_t = res$accept[3], sim_seed = job$sim_seed, k = job$k)
  }, error = function(e) data.frame(S = job$S, r = job$r, ok = FALSE,
                                    err = conditionMessage(e), F1_point = NA_real_, F1_median = NA_real_,
                                    d = NA_real_, nclust_point = NA_integer_, nclust_median = NA_integer_,
                                    n_unique = NA_integer_, exact = NA, thr_mean = NA_real_, acc_t = NA_real_,
                                    sim_seed = job$sim_seed, k = job$k))
}

say("Дымовой прогон 3 реплик...")
sm <- do.call(rbind, lapply(jobs[c(1, 200, 400)], one_rep))
print(sm[, c("S","r","ok","F1_point","F1_median","n_unique")], row.names = FALSE)
stopifnot(all(sm$ok))

cl <- parallel::makeCluster(16)
parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
parallel::clusterExport(cl, c("pair_f1","cl_point","run_one"), envir = environment())
chunks <- split(seq_along(jobs), ceiling(seq_along(jobs)/60))
res_all <- list(); t0 <- Sys.time()
for (ci in seq_along(chunks)) {
  rr <- parallel::parLapplyLB(cl, jobs[chunks[[ci]]], one_rep)
  res_all[[ci]] <- do.call(rbind, rr)
  df0 <- do.call(rbind, res_all)
  write.csv(df0, file.path(SD, "s1_median_gate.csv"), row.names = FALSE)
  say("чанк ", ci, "/", length(chunks), ": готово ", nrow(df0), "; ошибок ", sum(!df0$ok),
      "; прошло ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " мин")
}
parallel::stopCluster(cl)
df <- do.call(rbind, res_all)
if (any(!df$ok)) { say("ОШИБКИ:"); print(df[!df$ok, c("S","r","err")], row.names = FALSE) }

d <- df$d[df$ok & is.finite(df$d)]
set.seed(20261207)
bm <- replicate(10000, mean(sample(d, length(d), replace = TRUE)))
ci <- quantile(bm, c(0.025, 0.975)); lower <- unname(ci[1])
say("Реплик в анализе ", length(d), "; max U ", max(df$n_unique, na.rm = TRUE),
    "; все exact ", all(df$exact[df$ok]))
say("F1@0.05 медиана ", round(median(df$F1_point, na.rm = TRUE), 4),
    "; VI-медиана медиана ", round(median(df$F1_median, na.rm = TRUE), 4))
say("Разница d: среднее ", round(mean(d), 4), "; медиана ", round(median(d), 4),
    "; 95% CI [", round(ci[1], 4), ", ", round(ci[2], 4), "]")
say("Заранее порог -0.01; нижняя граница ", round(lower, 4),
    "; ГЕЙТ ", if (lower >= -0.01) "ПРОЙДЕН" else "ПРОВАЛ")
say("лучше ", sum(d > 1e-9), "; хуже ", sum(d < -1e-9), "; ничьих ", sum(abs(d) <= 1e-9))
for (S in c(20L, 40L, 60L)) {
  z <- df[df$S == S & df$ok, ]
  say("── S=", S, ": F1 point ", round(median(z$F1_point), 4),
      "; median ", round(median(z$F1_median), 4), "; среднее d ", round(mean(z$d), 4),
      "; кластеров point ", median(z$nclust_point), "/ median ", median(z$nclust_median),
      " (истина ", S, ")")
}
writeLines(out, file.path(SD, "step11.txt"), useBytes = TRUE)
say("Готово. Лог: benchmarks/sim/step11.txt; таблица: s1_median_gate.csv")