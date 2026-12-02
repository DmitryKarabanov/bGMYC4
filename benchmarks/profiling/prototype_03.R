## ══════════════════════════════════════════════════════════════════
## 0.3 · Шаг 3.4. Прототип E в производственной форме.
##   Цена подготовки · сквозной выигрыш · эквивалентность в цепи · n = 0
##   ПАКЕТ НЕ МЕНЯЕТСЯ. Запуск ~1.5–2 мин.
## ══════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"
PD   <- file.path(REPO, "benchmarks", "profiling")
DIRB <- file.path(REPO, "benchmarks", "bosmina")
M    <- 5000L      # длина цепи для сквозного замера
REPS <- 2L         # пар прогонов A/E
CAP  <- 10         # алфавит не больше CAP*n, иначе исходный путь
dir.create(PD, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(bGMYC4))
data(east10, package = "bGMYC4")
out <- character(0)
say  <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }
lik_pkg <- bGMYC4::bgmyc.lik

## ── Расширенная подготовка: ленивый кэш (среда = изменяемое состояние) ──
dataprep2 <- function(tr) {
  d <- bGMYC4::bgmyc.dataprep(tr)
  d$NN    <- tr$Nnode
  d$keys  <- as.character(seq_len(d$NN))
  d$cache <- new.env(parent = emptyenv())
  d$stat  <- new.env(parent = emptyenv())
  assign("built", 0L, d$stat); assign("skipped", 0L, d$stat); assign("build_s", 0, d$stat)
  d
}
build_tab <- function(d, ti) {
  n <- d$n[[ti]]
  if (n < 1L) return(FALSE)                    # n = 0 -> исходный путь
  mat <- d$list.i.mat[[ti]]; sn <- d$list.s.nod[[ti]]
  blk <- mat[seq_len(n), , drop = FALSE]
  vc <- sort(unique(as.vector(blk))); L <- length(vc)
  if (L > CAP * n) return(FALSE)               # алфавит велик -> исходный путь
  NN <- d$NN
  idx <- match(blk, vc); dim(idx) <- dim(blk)
  key <- (rep(seq_len(NN), each = n) - 1L) * L + as.vector(idx)
  cnt <- matrix(tabulate(key, nbins = NN * L), nrow = L, ncol = NN)
  vy <- sort(unique(mat[n + 1, ])); iy <- match(mat[n + 1, ], vy)
  list(vc = vc, cnt = cnt, vy = vy, iy = iy,
       num_c = sum(sn[seq_len(n), , drop = FALSE]), num_y = sum(sn[n + 1, ]))
}
get_tab <- function(d, ti) {
  k <- d$keys[ti]
  tb <- get0(k, envir = d$cache, inherits = FALSE)
  if (!is.null(tb)) return(tb)
  t0 <- system.time(tb <- build_tab(d, ti))[["elapsed"]]
  assign("build_s", get0("build_s", d$stat) + t0, d$stat)
  if (isFALSE(tb)) assign("skipped", get0("skipped", d$stat) + 1L, d$stat)
  else            assign("built",   get0("built",   d$stat) + 1L, d$stat)
  assign(k, tb, envir = d$cache)
  tb
}
likE2 <- function(params, data) {
  ti <- as.integer(params[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(-Inf)
  tb <- get_tab(data, ti)
  if (isFALSE(tb)) return(lik_pkg(params, data))
  x <- data$internod
  pvc <- tb$vc^params[2]; pvc[tb$vc == 0] <- 0
  pvy <- tb$vy^params[1]; pvy[tb$vy == 0] <- 0
  cs <- as.numeric(crossprod(tb$cnt, pvc)); last <- pvy[tb$iy]
  dc <- sum(cs * x); dy <- sum(last * x)
  if (dc <= 0 || dy <= 0) return(-Inf)
  b <- (tb$num_c / dc) * cs + (tb$num_y / dy) * last
  if (any(b <= 0)) return(-Inf)
  o <- sum(log(b) - b * x); if (!is.finite(o)) return(-Inf); o
}
run_chain <- function(dat, lik, sc, st, m) {
  set.seed(42)
  el <- system.time(r <- suppressMessages(bGMYC4::bgmyc.gibbs(dat, m = m, burnin = 0,
                                                              thinning = 1, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = dat$tree$Nnode,
                                                              scale = sc, start = st, likelihood = lik, prior = bGMYC4::bgmyc.prior)))[["elapsed"]]
  list(time = el, r = r)
}

e200 <- ape::keep.tip(east10[[1]], east10[[1]]$tip.label[1:200])
TREES <- list(
  east10_200 = list(tr = e200, st = c(0.3, 1.0, 20),
                    sc = c(3.410213417155656, 4.273916906120883, 10.818436474120736)),
  bosmina220 = list(tr = readRDS(file.path(DIRB, "mcc_collapsed.rds")), st = c(0.3, 1.0, 37),
                    sc = c(3.1250226828681691, 6.5613566085664425, 13.780461556085907)),
  bosmina601 = list(tr = readRDS(file.path(DIRB, "mcc_full.rds")), st = c(0.3, 1.0, 20),
                    sc = c(1.0007751753063707, 62.128037815637931, 10.818436474120743)))

rows <- list(); k <- 0
for (nm in names(TREES)) {
  cf <- TREES[[nm]]; tr <- cf$tr; NN <- tr$Nnode
  t1 <- system.time(d1 <- bGMYC4::bgmyc.dataprep(tr))[["elapsed"]]
  t2 <- system.time(d2 <- dataprep2(tr))[["elapsed"]]
  say("── ", nm, ": ", length(tr$tip.label), " типсов; dataprep ", round(t1, 3),
      " с; dataprep2 ", round(t2, 3), " с")
  
  ## Эквивалентность на широкой сетке порогов и состояний
  tis <- unique(as.integer(round(seq(2, NN, length.out = 25))))
  sts <- expand.grid(py = c(0.01, 0.3, 1.2), pc = c(0.8, 1.5))
  dmax <- 0; nfall <- 0L
  for (ti in tis) for (i in seq_len(nrow(sts))) {
    p <- c(sts$py[i], sts$pc[i], ti)
    a <- lik_pkg(p, d1); e <- likE2(p, d2)
    if (is.finite(a) && is.finite(e)) dmax <- max(dmax, abs(a - e))
    if (isFALSE(get0(d2$keys[ti], envir = d2$cache, inherits = FALSE))) nfall <- nfall + 1L
  }
  say("   сетка ", length(tis), " порогов × ", nrow(sts), " состояний: макс|Δ| = ",
      format(dmax, digits = 3), "; исходным путём ", nfall, " вызовов")
  
  p0 <- c(0.3, 1.0, NN)
  say("   крайний порог ", NN, ": n = ", d1$n[[NN]],
      "; identical(A, E) = ", identical(lik_pkg(p0, d1), likE2(p0, d2)))
  
  ## Сквозной замер с чередованием; кэш E сбрасывается перед каждым прогоном
  tA <- numeric(0); tE <- numeric(0); rA <- NULL; rE <- NULL
  for (rp in seq_len(REPS)) {
    a <- run_chain(d1, lik_pkg, cf$sc, cf$st, M); tA <- c(tA, a$time); rA <- a$r
    d2$cache <- new.env(parent = emptyenv())
    assign("built", 0L, d2$stat); assign("skipped", 0L, d2$stat); assign("build_s", 0, d2$stat)
    e <- run_chain(d2, likE2, cf$sc, cf$st, M); tE <- c(tE, e$time); rE <- e$r
  }
  ok13  <- identical(rA$par[, 1:3], rE$par[, 1:3])
  d4    <- max(abs(rA$par[, 4] - rE$par[, 4]))
  okacc <- identical(rA$accept, rE$accept)
  okpm  <- identical(spec.probmat(rA), spec.probmat(rE))
  tabs  <- Filter(is.list, as.list(d2$cache))
  mbtab <- sum(vapply(tabs, function(z) as.numeric(object.size(z$cnt)), numeric(1))) / 1e6
  mbmat <- as.numeric(object.size(d1$list.i.mat)) / 1e6
  sp    <- median(tA) / median(tE)
  say("   цепь ", M, ": A ", round(median(tA), 2), " с (", paste(round(tA, 2), collapse = "/"),
      "); E ", round(median(tE), 2), " с (", paste(round(tE, 2), collapse = "/"),
      "); выигрыш x", round(sp, 2))
  say("   кэш: построено ", get0("built", d2$stat), ", пропущено ", get0("skipped", d2$stat),
      "; построение ", round(get0("build_s", d2$stat), 2), " с; таблицы ", round(mbtab, 1),
      " МБ против list.i.mat ", round(mbmat, 1), " МБ")
  say("   эквивалентность: par[,1:3] identical=", ok13, "; макс|Δ logpost|=", format(d4, digits = 3),
      "; accept identical=", okacc, "; probmat identical=", okpm)
  k <- k + 1
  rows[[k]] <- data.frame(tree = nm, tips = length(tr$tip.label), mcmc = M,
                          t_dataprep = t1, t_dataprep2 = t2, t_A = median(tA), t_E = median(tE), speedup = sp,
                          tab_built = get0("built", d2$stat), tab_skipped = get0("skipped", d2$stat),
                          build_s = get0("build_s", d2$stat), mb_tab = mbtab, mb_mat = mbmat,
                          grid_max_diff = dmax, chain_par123_identical = ok13, chain_logpost_diff = d4,
                          accept_identical = okacc, probmat_identical = okpm)
}
res <- do.call(rbind, rows)
write.csv(res, file.path(PD, "step03d.csv"), row.names = FALSE)
say("── Сводка ──")
say(paste(capture.output(print(res[, c("tree","t_A","t_E","speedup","build_s","mb_tab","mb_mat",
                                       "chain_par123_identical","chain_logpost_diff")],
                               row.names = FALSE, digits = 4)), collapse = "\n"))
say("Сохранено: step03d.csv, step03d.txt")
writeLines(out, file.path(PD, "step03d.txt"), useBytes = TRUE)