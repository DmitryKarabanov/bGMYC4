## ══ 0.3 · 3.4b. Диагностика: где потерялся выигрыш (пакет не трогаем) ══
REPO <- "C:/GEN/bGMYC4"; PD <- file.path(REPO,"benchmarks","profiling")
DIRB <- file.path(REPO,"benchmarks","bosmina"); CAP <- 10
suppressPackageStartupMessages(library(bGMYC4)); data(east10, package="bGMYC4")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }
lik_pkg <- bGMYC4::bgmyc.lik

## Таймер БЕЗ gc (это и было одним из подозреваемых)
timeit <- function(f, min_time = 0.25, reps = 3L) {
  N <- 10L
  repeat {
    el <- system.time(for (i in seq_len(N)) f(), gcFirst = FALSE)[["elapsed"]]
    if (el >= min_time || N >= 1e6L) break
    fac <- if (el > 1e-3) min_time/el else 10
    N <- as.integer(min(1e6, max(2*N, ceiling(N*fac))))
  }
  ts <- replicate(reps, system.time(for (i in seq_len(N)) f(), gcFirst = FALSE)[["elapsed"]]/N)
  1000*median(ts)
}
build_tab <- function(d, ti) {
  n <- d$n[[ti]]; if (n < 1L) return(FALSE)
  mat <- d$list.i.mat[[ti]]; sn <- d$list.s.nod[[ti]]
  blk <- mat[seq_len(n), , drop=FALSE]
  vc <- sort(unique(as.vector(blk))); L <- length(vc)
  if (L > CAP*n) return(FALSE)
  NN <- d$NN
  idx <- match(blk, vc); dim(idx) <- dim(blk)
  key <- (rep(seq_len(NN), each=n) - 1L)*L + as.vector(idx)
  cnt <- matrix(tabulate(key, nbins = NN*L), nrow=L, ncol=NN)
  vy <- sort(unique(mat[n+1, ])); iy <- match(mat[n+1, ], vy)
  list(vc=vc, cnt=cnt, vy=vy, iy=iy,
       num_c=sum(sn[seq_len(n),,drop=FALSE]), num_y=sum(sn[n+1,]))
}
prep2 <- function(tr) {
  d <- bGMYC4::bgmyc.dataprep(tr); d$NN <- tr$Nnode
  d$keys <- as.character(seq_len(d$NN)); d$cache <- new.env(parent=emptyenv()); d
}
## get_tab БЕЗ system.time внутри — никакого gc на построение
get_tab <- function(d, ti) {
  k <- d$keys[ti]
  tb <- get0(k, envir=d$cache, inherits=FALSE)
  if (!is.null(tb)) return(tb)
  tb <- build_tab(d, ti); assign(k, tb, envir=d$cache); tb
}
arith <- function(par, tb, x) {
  pvc <- tb$vc^par[2]; pvc[tb$vc == 0] <- 0
  pvy <- tb$vy^par[1]; pvy[tb$vy == 0] <- 0
  cs <- as.numeric(crossprod(tb$cnt, pvc)); last <- pvy[tb$iy]
  dc <- sum(cs*x); dy <- sum(last*x)
  if (dc <= 0 || dy <= 0) return(-Inf)
  b <- (tb$num_c/dc)*cs + (tb$num_y/dy)*last
  if (any(b <= 0)) return(-Inf)
  o <- sum(log(b) - b*x); if (!is.finite(o)) return(-Inf); o
}
likE2 <- function(par, data) {
  ti <- as.integer(par[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(-Inf)
  tb <- get_tab(data, ti)
  if (isFALSE(tb)) return(lik_pkg(par, data))
  arith(par, tb, data$internod)
}
TREES <- list(east10_200 = ape::keep.tip(east10[[1]], east10[[1]]$tip.label[1:200]),
              bosmina601 = readRDS(file.path(DIRB,"mcc_full.rds")))
for (nm in names(TREES)) {
  tr <- TREES[[nm]]; d1 <- bGMYC4::bgmyc.dataprep(tr); d2 <- prep2(tr); ti <- 20L
  par <- c(0.3, 1.0, ti); invisible(likE2(par, d2))       # прогрев кэша
  tb <- get_tab(d2, ti); x <- d2$internod
  tgc <- system.time(gc(), gcFirst = FALSE)[["elapsed"]]
  tA  <- timeit(function() lik_pkg(par, d1))
  tAr <- timeit(function() arith(par, tb, x))
  tGt <- timeit(function() get_tab(d2, ti))
  tE2 <- timeit(function() likE2(par, d2))
  say("── ", nm, ": алфавит L=", length(tb$vc), " n=", d2$n[[ti]],
      "; gc() = ", round(1000*tgc, 1), " мс")
  say("   A ", round(tA,4), " | чистая арифметика ", round(tAr,4),
      " | get_tab ", round(tGt,4), " | likE2 тёплый ", round(tE2,4), " мс")
  say("   накладные = likE2 − арифметика = ", round(tE2 - tAr, 4),
      " мс; выигрыш арифметики x", round(tA/tAr, 2), "; likE2 x", round(tA/tE2, 2))
  ## короткая цепь: A против E2 без gc в построениях
  sc <- c(3, 5, max(1, round(tr$Nnode/20))); st <- c(0.3, 1.0, ti)
  run <- function(dat, lik) { set.seed(42)
    system.time(invisible(suppressMessages(bGMYC4::bgmyc.gibbs(dat, m=2000, burnin=0,
                                                               thinning=1, py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=tr$Nnode, scale=sc, start=st,
                                                               likelihood=lik, prior=bGMYC4::bgmyc.prior))), gcFirst=FALSE)[["elapsed"]] }
  d2$cache <- new.env(parent=emptyenv())
  a <- run(d1, lik_pkg); e <- run(d2, likE2)
  say("   цепь 2000: A ", round(a,2), " с; E2 ", round(e,2), " с; x", round(a/e,2),
      "; таблиц в кэше ", length(as.list(d2$cache)))
}
writeLines(out, file.path(PD,"step03e.txt"), useBytes=TRUE)