## ══ 1.2b · Шар по сырой VI: ширина на Bosmina + покрытие истины на S1a ══
## ЗАРАНЕЕ: уровень 0.95; тревога при покрытии < 80 %; интервал Уилсона.
## Покрытие — диагностика, не подгоночный параметр: level не меняем по результату.
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO, "benchmarks", "sim"); BM <- file.path(REPO, "benchmarks", "bosmina")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
if (!exists("bgmyc.ball", mode = "function")) stop("Установи ветку fast-lik")
out <- character(0); say <- function(...) { z <- paste0(...); cat(z, "\n"); out <<- c(out, z) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")),
    "; ape ", as.character(packageVersion("ape")))
wilson <- function(x, n, z = 1.959964) {
  ph <- x / n; d <- 1 + z^2 / n
  ctr <- (ph + z^2 / (2*n)) / d
  hw <- z / d * sqrt(ph*(1-ph)/n + z^2/(4*n^2))
  c(lo = max(0, ctr - hw), hi = min(1, ctr + hw))
}

## ═══ A. Bosmina: шар из сохранённых объектов (секунды) ═══
mB <- readRDS(file.path(BM, "local_median_800hap.rds"))
pB <- readRDS(file.path(BM, "local_partitions_800hap.rds"))
bB <- bgmyc.ball(pB, mB, 0.95)
say("── Bosmina 800-hap: радиус ", round(bB$radius, 4), " нат; масса ", round(bB$mass, 4),
    "; внутри ", bB$n_inside, " из ", bB$n_unique,
    "; линий ", bB$nclust_range[1], "-", bB$nclust_range[2],
    " (взвеш. среднее ", round(bB$nclust_mean, 2), ")")
for (lev in c(0.5, 0.8, 0.9, 0.95, 0.99)) {
  bb <- bgmyc.ball(pB, mB, lev)
  say("   level ", lev, ": радиус ", round(bb$radius, 4), "; внутри ", bb$n_inside,
      "; линий ", bb$nclust_range[1], "-", bb$nclust_range[2])
}
kkB <- apply(pB$partitions, 1L, max); oB <- order(kkB); cwB <- cumsum(pB$weights[oB])
qB <- vapply(c(0.025, 0.5, 0.975), function(a) kkB[oB][which(cwB >= a)[1L]], numeric(1))
say("   число линий по всему апостериору (взвеш. 2.5/50/97.5 %): ",
    paste(qB, collapse = " / "))
write.csv(data.frame(config = "B2_800_hap", level = 0.95, radius = bB$radius,
                     mass = bB$mass, n_inside = bB$n_inside, n_unique = bB$n_unique,
                     nclust_lo = bB$nclust_range[1], nclust_hi = bB$nclust_range[2],
                     nclust_mean = bB$nclust_mean, q025 = qB[1], q50 = qB[2], q975 = qB[3]),
          file.path(BM, "ball_800hap.csv"), row.names = FALSE)

## ═══ B. Покрытие истины на S1a (510 реплик, протокол гейта) ═══
run_one <- function(tr, sc, seed, m = 50000) { set.seed(seed)
  suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = m %/% 10,
                                   thinning = if (m >= 50000) 50 else 10, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
                                   t1 = 2, t2 = NULL, scale = sc, start = NULL, likelihood = bgmyc.lik_fast)) }
tune <- function(tr, sc0, seed) { sc <- sc0; sgn <- c(-1,-1,1); prev <- NULL; a <- NULL
for (i in 1:6) { a <- run_one(tr, sc, seed, 3000)$accept
if (!is.null(prev)) for (k in 1:3) if (abs(a[k]-.30) > abs(prev[k]-.30)) sgn[k] <- -sgn[k]
prev <- a; sc <- pmax(0.05, sc * exp(sgn * 2 * (a - .30))) }
list(scale = sc, accept = a) }
tree_ok <- function(tr) {
  n <- ape::Ntip(tr); term <- tr$edge.length[tr$edge[, 2] <= n]
  all(is.finite(tr$edge.length)) && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
    length(term) == n && all(term > 0) }
make_fixture <- function(S, r) {
  for (k in 0:10) {
    sd <- 1000L*S + r + 100000L*k
    s <- sim_s1a(S, N = 601L, seed = sd, crown_mode = "shared", kappa = 0.5)
    if (tree_ok(s$tree)) return(list(s = s, k = k))
  }
  stop("Нет пригодной фикстуры S=", S, " r=", r) }
new_row <- function(S, r) list(S = S, r = r, ok = FALSE, err = "",
                               nclust_median = NA_integer_, n_unique = NA_integer_, vi_truth = NA_real_,
                               r50 = NA_real_, r80 = NA_real_, r90 = NA_real_, r95 = NA_real_, r99 = NA_real_,
                               mass95 = NA_real_, n_inside95 = NA_integer_, lo95 = NA_integer_, hi95 = NA_integer_,
                               covered95 = NA, thr_median = NA_real_, secs = NA_real_)

tc <- read.csv(file.path(SD, "tune_s1a.csv")); SC <- list()
for (S in c(20L, 40L, 60L)) {
  f1 <- make_fixture(S, 1L)
  sc0 <- as.numeric(tc[tc$S == S, c("scale1","scale2","scale3")])
  z <- tune(f1$s$tree, sc0, 2000L*S + 1L); SC[[as.character(S)]] <- z$scale
  say("настройка S=", S, ": scale ", paste(round(z$scale,3), collapse="/"))
}
jobs <- list(); idx <- 0L
for (S in c(20L, 40L, 60L)) for (r in 1:170) {
  f <- make_fixture(S, r); idx <- idx + 1L
  jobs[[idx]] <- list(S = S, r = r, sc = SC[[as.character(S)]],
                      tree = f$s$tree, truth = f$s$truth)
}
say("Фикстур: ", length(jobs))

one_rep <- function(job) {
  z <- new_row(job$S, job$r)
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    tr <- job$tree; tv <- job$truth[tr$tip.label]
    res <- run_one(tr, job$sc, 2000L*job$S + job$r)
    p <- bgmyc.partitions(res); m <- bgmyc.median(p); med <- m$partition
    b <- bgmyc.ball(p, m, 0.95)
    z$nclust_median <- m$n_clusters; z$n_unique <- p$n_unique
    z$vi_truth <- bGMYC4:::.vi(tv, med[names(tv)])
    z$r95 <- b$radius; z$mass95 <- b$mass; z$n_inside95 <- b$n_inside
    z$lo95 <- b$nclust_range[1]; z$hi95 <- b$nclust_range[2]
    z$covered95 <- z$vi_truth <= b$radius
    z$r50 <- bgmyc.ball(p, m, 0.5)$radius
    z$r80 <- bgmyc.ball(p, m, 0.8)$radius
    z$r90 <- bgmyc.ball(p, m, 0.9)$radius
    z$r99 <- bgmyc.ball(p, m, 0.99)$radius
    z$thr_median <- median(res$par[, 3])
    z$secs <- proc.time()[["elapsed"]] - t0; z$ok <- TRUE
  }, error = function(e) { z$err <<- conditionMessage(e) })
  as.data.frame(z)
}
say("Дымовой прогон 2 реплик...")
stopifnot(all(do.call(rbind, lapply(jobs[c(1, 300)], one_rep))$ok))

run_parallel <- function(jobs, ncores = 16L, chunk = 60L) {
  cl <- parallel::makeCluster(ncores)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
  parallel::clusterExport(cl, c("run_one", "new_row"), envir = globalenv())
  chunks <- split(seq_along(jobs), ceiling(seq_along(jobs)/chunk))
  res_all <- list(); t0 <- Sys.time()
  for (ci in seq_along(chunks)) {
    res_all[[ci]] <- do.call(rbind, parallel::parLapplyLB(cl, jobs[chunks[[ci]]], one_rep))
    df0 <- do.call(rbind, res_all)
    write.csv(df0, file.path(SD, "s1_ball_coverage.csv"), row.names = FALSE)
    say("чанк ", ci, "/", length(chunks), ": готово ", nrow(df0), "; ошибок ", sum(!df0$ok),
        "; прошло ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " мин")
  }
  do.call(rbind, res_all)
}
df <- run_parallel(jobs); ok <- df$ok
if (any(!ok)) { say("ОШИБКИ:"); print(df[!ok, c("S","r","err")], row.names = FALSE) }

g <- read.csv(file.path(SD, "s1_median_gate.csv"))
mg <- merge(df[ok, c("S","r","nclust_median")], g[, c("S","r","nclust_median")],
            by = c("S","r"), suffixes = c("_new","_gate"))
say("Кросс-проверка с гейтом: реплик ", nrow(mg),
    "; несовпадений числа кластеров ", sum(mg$nclust_median_new != mg$nclust_median_gate))

n <- sum(ok); x <- sum(df$covered95[ok]); w <- wilson(x, n)
say("ПОКРЫТИЕ 0.95: ", x, " из ", n, " = ", round(100*x/n, 1), " %",
    "; Уилсон 95 % [", round(100*w[1], 1), ", ", round(100*w[2], 1), "] %",
    "; ТРЕВОГА(<80%) ", if (x/n < 0.80) "ДА" else "нет")
say("Радиус 0.95: медиана ", round(median(df$r95[ok]), 4),
    " нат; диапазон ", round(min(df$r95[ok]), 4), "-", round(max(df$r95[ok]), 4))
say("VI(истина, медиана): медиана ", round(median(df$vi_truth[ok]), 4), " нат")
say("Калибровка (покрытие при номинальном уровне):")
for (tg in c("r50","r80","r90","r95","r99")) {
  lev <- as.numeric(sub("r", "", tg)) / 100
  xx <- sum(df$vi_truth[ok] <= df[[tg]][ok]); ww <- wilson(xx, n)
  say("   ", lev, ": ", round(100*xx/n, 1), " % [", round(100*ww[1], 1),
      ", ", round(100*ww[2], 1), "]")
}
for (S in c(20L, 40L, 60L)) {
  i <- df$S == S & ok; xx <- sum(df$covered95[i]); nn <- sum(i); ww <- wilson(xx, nn)
  say("── S=", S, ": покрытие ", round(100*xx/nn, 1), " % [", round(100*ww[1], 1),
      ", ", round(100*ww[2], 1), "]; радиус медиана ", round(median(df$r95[i]), 4),
      "; линий в шаре ", min(df$lo95[i]), "-", max(df$hi95[i]))
}
writeLines(out, file.path(SD, "step14.txt"), useBytes = TRUE)
say("Готово. Лог: benchmarks/sim/step14.txt; таблицы: s1_ball_coverage.csv, bosmina/ball_800hap.csv")