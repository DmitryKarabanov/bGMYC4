## ══ 1.2c · Kingman-контроль калибровки шара (150 реплик) ══
## ЗАРАНЕЕ: уровень 0.95, тревога <80%, интервал Уилсона; level не подгоняем.
## Правило: покрытие >=80% -> переуверенность была артефактом детерминированной
## фикстуры; <80% -> свойство модели, тревога остаётся (адрес 2.0/2.2/2.4).
## Контроль меняет ТОЛЬКО случайность глубины кроны; E[глубина] сохранена.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate_k.R"), encoding = "UTF-8")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
out <- character(0); say <- function(...) { z <- paste0(...); cat(z, "\n"); out <<- c(out, z) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")))

cl0 <- parallel::makeCluster(1)
pf <- parallel::clusterEvalQ(cl0, { library(bGMYC4)
  c(ver = as.character(packageVersion("bGMYC4")),
    ball = exists("bgmyc.ball", mode = "function"),
    median = exists("bgmyc.median", mode = "function")) })
parallel::stopCluster(cl0)
say("Пре-флайт воркера: ", paste(names(pf[[1]]), pf[[1]], collapse = "; "))
stopifnot(pf[[1]]["ball"] == "TRUE", pf[[1]]["median"] == "TRUE")

wilson <- function(x, n, z = 1.959964) {
  ph <- x/n; d <- 1 + z^2/n
  ctr <- (ph + z^2/(2*n))/d
  hw <- z/d * sqrt(ph*(1-ph)/n + z^2/(4*n^2))
  c(lo = max(0, ctr - hw), hi = min(1, ctr + hw))
}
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
    s <- sim_s1k(S, N = 601L, seed = 3000L*S + r + 100000L*k)
    if (tree_ok(s$tree)) return(list(s = s, k = k))
  }
  stop("Нет пригодной фикстуры S=", S, " r=", r) }
new_row <- function(S, r) list(S = S, r = r, ok = FALSE, err = "",
                               nclust_median = NA_integer_, n_unique = NA_integer_, vi_truth = NA_real_,
                               r50 = NA_real_, r80 = NA_real_, r90 = NA_real_, r95 = NA_real_, r99 = NA_real_,
                               lo95 = NA_integer_, hi95 = NA_integer_, covered95 = NA,
                               cv_depth = NA_real_, n_redraw = NA_integer_, n_forced = NA_integer_, secs = NA_real_)

tc <- read.csv(file.path(SD, "tune_s1a.csv")); SC <- list()
for (S in c(20L, 40L, 60L)) {
  f1 <- make_fixture(S, 1L)
  sc0 <- as.numeric(tc[tc$S == S, c("scale1","scale2","scale3")])
  z <- tune(f1$s$tree, sc0, 4000L*S + 1L); SC[[as.character(S)]] <- z$scale
  say("настройка S=", S, ": scale ", paste(round(z$scale,3), collapse="/"),
      "; accept ", paste(round(z$accept,3), collapse="/"))
}
jobs <- list(); idx <- 0L
for (S in c(20L, 40L, 60L)) for (r in 1:50) {
  f <- make_fixture(S, r); idx <- idx + 1L
  jobs[[idx]] <- list(S = S, r = r, sc = SC[[as.character(S)]], tree = f$s$tree,
                      truth = f$s$truth, diag = f$s$diag)
}
say("Фикстур: ", length(jobs), "; cv глубины кроны медиана ",
    round(median(vapply(jobs, function(j) j$diag$cv_scaled_depth, numeric(1))), 3),
    " (у shared-фикстуры 0); перерисовок всего ",
    sum(vapply(jobs, function(j) j$diag$n_redraw, integer(1))),
    "; принудительных ", sum(vapply(jobs, function(j) j$diag$n_forced, integer(1))))

one_rep <- function(job) {
  z <- new_row(job$S, job$r)
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    tr <- job$tree; tv <- job$truth[tr$tip.label]
    res <- run_one(tr, job$sc, 4000L*job$S + job$r)
    p <- bgmyc.partitions(res); m <- bgmyc.median(p); med <- m$partition
    b <- bgmyc.ball(p, m, 0.95)
    z$nclust_median <- m$n_clusters; z$n_unique <- p$n_unique
    z$vi_truth <- bGMYC4:::.vi(tv, med[names(tv)])
    z$r95 <- b$radius; z$lo95 <- b$nclust_range[1]; z$hi95 <- b$nclust_range[2]
    z$covered95 <- z$vi_truth <= b$radius
    z$r50 <- bgmyc.ball(p, m, 0.5)$radius
    z$r80 <- bgmyc.ball(p, m, 0.8)$radius
    z$r90 <- bgmyc.ball(p, m, 0.9)$radius
    z$r99 <- bgmyc.ball(p, m, 0.99)$radius
    z$cv_depth <- job$diag$cv_scaled_depth
    z$n_redraw <- job$diag$n_redraw; z$n_forced <- job$diag$n_forced
    z$secs <- proc.time()[["elapsed"]] - t0; z$ok <- TRUE
  }, error = function(e) { z$err <<- conditionMessage(e) })
  as.data.frame(z)
}
say("Дымовой прогон 2 реплик...")
stopifnot(all(do.call(rbind, lapply(jobs[c(1, 100)], one_rep))$ok))

run_parallel <- function(jobs, ncores = 16L, chunk = 50L) {
  cl <- parallel::makeCluster(ncores)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
  parallel::clusterExport(cl, c("run_one", "new_row"), envir = globalenv())
  chunks <- split(seq_along(jobs), ceiling(seq_along(jobs)/chunk))
  res_all <- list(); t0 <- Sys.time()
  for (ci in seq_along(chunks)) {
    res_all[[ci]] <- do.call(rbind, parallel::parLapplyLB(cl, jobs[chunks[[ci]]], one_rep))
    df0 <- do.call(rbind, res_all)
    write.csv(df0, file.path(SD, "s1_ball_kingman.csv"), row.names = FALSE)
    say("чанк ", ci, "/", length(chunks), ": готово ", nrow(df0), "; ошибок ", sum(!df0$ok),
        "; прошло ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " мин")
  }
  do.call(rbind, res_all)
}
df <- run_parallel(jobs); ok <- df$ok
if (any(!ok)) { say("ОШИБКИ:"); print(df[!ok, c("S","r","err")], row.names = FALSE) }
n <- sum(ok); x <- sum(df$covered95[ok]); w <- wilson(x, n)
say("Kingman-контроль: cv глубины медиана ", round(median(df$cv_depth[ok]), 3))
say("ПОКРЫТИЕ 0.95: ", x, " из ", n, " = ", round(100*x/n, 1), " %",
    "; Уилсон [", round(100*w[1], 1), ", ", round(100*w[2], 1), "] %",
    "; ТРЕВОГА(<80%) ", if (x/n < 0.80) "ДА" else "нет")
say("Радиус 0.95 медиана ", round(median(df$r95[ok]), 4),
    " нат; VI(истина, медиана) медиана ", round(median(df$vi_truth[ok]), 4), " нат")
say("Калибровка:")
for (tg in c("r50","r80","r90","r95","r99")) {
  lev <- as.numeric(sub("r", "", tg))/100
  xx <- sum(df$vi_truth[ok] <= df[[tg]][ok]); ww <- wilson(xx, n)
  say("   ", lev, ": ", round(100*xx/n, 1), " % [", round(100*ww[1], 1), ", ", round(100*ww[2], 1), "]")
}
for (S in c(20L, 40L, 60L)) {
  i <- df$S == S & ok; xx <- sum(df$covered95[i]); nn <- sum(i); ww <- wilson(xx, nn)
  say("── S=", S, ": покрытие ", round(100*xx/nn, 1), " % [", round(100*ww[1], 1),
      ", ", round(100*ww[2], 1), "]; радиус медиана ", round(median(df$r95[i]), 4),
      "; кластеров медиана ", median(df$nclust_median[i]), " (истина ", S, ")")
}
say("Сравнение: shared-фикстура дала 44.7 % [40.4, 49.0] при номинале 0.95.")
say("Заранее объявленное правило → ",
    if (x/n >= 0.80) "ПЕРЕУВЕРЕННОСТЬ БЫЛА АРТЕФАКТОМ ФИКСТУРЫ"
    else "СВОЙСТВО МОДЕЛИ: тревога остаётся, адрес 2.0/2.2/2.4")
writeLines(out, file.path(SD, "step15.txt"), useBytes = TRUE)
say("Готово. Лог: benchmarks/sim/step15.txt; таблица: s1_ball_kingman.csv")