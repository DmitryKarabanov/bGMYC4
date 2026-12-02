## ══ 0.3 · 3.4c. Прототип E после исправлений: as.double + без gc в get_tab ══
REPO <- "C:/GEN/bGMYC4"; PD <- file.path(REPO,"benchmarks","profiling")
DIRB <- file.path(REPO,"benchmarks","bosmina")
M <- 5000L; REPS <- 2L; CAP <- 10
dir.create(PD, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages(library(bGMYC4)); data(east10, package="bGMYC4")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }
lik_pkg <- bGMYC4::bgmyc.lik
gct <- function() tryCatch(as.numeric(gc.time(FALSE)), error=function(e) NA_real_)

timeit <- function(f, min_time=0.25, reps=3L) {
  N <- 10L
  repeat {
    el <- system.time(for (i in seq_len(N)) f(), gcFirst=FALSE)[["elapsed"]]
    if (el >= min_time || N >= 1e6L) break
    fac <- if (el > 1e-3) min_time/el else 10
    N <- as.integer(min(1e6, max(2*N, ceiling(N*fac))))
  }
  ts <- replicate(reps, system.time(for (i in seq_len(N)) f(), gcFirst=FALSE)[["elapsed"]]/N)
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
  cnt <- matrix(as.double(tabulate(key, nbins=NN*L)), nrow=L, ncol=NN)  # ← ИСПРАВЛЕНИЕ 1
  vy <- sort(unique(mat[n+1, ])); iy <- match(mat[n+1, ], vy)
  list(vc=vc, cnt=cnt, vy=vy, iy=iy,
       num_c=sum(sn[seq_len(n),,drop=FALSE]), num_y=sum(sn[n+1,]))
}
prep2 <- function(tr) {
  d <- bGMYC4::bgmyc.dataprep(tr); d$NN <- tr$Nnode
  d$keys <- as.character(seq_len(d$NN)); d$cache <- new.env(parent=emptyenv())
  d$stat <- new.env(parent=emptyenv())
  assign("built",0L,d$stat); assign("skipped",0L,d$stat); assign("build_s",0,d$stat); d
}
get_tab <- function(d, ti) {                                   # ← ИСПРАВЛЕНИЕ 2: без system.time
  k <- d$keys[ti]
  tb <- get0(k, envir=d$cache, inherits=FALSE)
  if (!is.null(tb)) return(tb)
  t0 <- proc.time()[["elapsed"]]; tb <- build_tab(d, ti)
  assign("build_s", get0("build_s",d$stat) + proc.time()[["elapsed"]] - t0, d$stat)
  if (isFALSE(tb)) assign("skipped", get0("skipped",d$stat)+1L, d$stat)
  else            assign("built",   get0("built",  d$stat)+1L, d$stat)
  assign(k, tb, envir=d$cache); tb
}
likE2 <- function(par, data) {
  ti <- as.integer(par[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(-Inf)
  tb <- get_tab(data, ti)
  if (isFALSE(tb)) return(lik_pkg(par, data))
  x <- data$internod
  pvc <- tb$vc^par[2]; pvc[tb$vc == 0] <- 0
  pvy <- tb$vy^par[1]; pvy[tb$vy == 0] <- 0
  cs <- as.numeric(crossprod(tb$cnt, pvc)); last <- pvy[tb$iy]
  dc <- sum(cs*x); dy <- sum(last*x)
  if (dc <= 0 || dy <= 0) return(-Inf)
  b <- (tb$num_c/dc)*cs + (tb$num_y/dy)*last
  if (any(b <= 0)) return(-Inf)
  o <- sum(log(b) - b*x); if (!is.finite(o)) return(-Inf); o
}
TREES <- list(
  east10_200 = list(tr=ape::keep.tip(east10[[1]], east10[[1]]$tip.label[1:200]), st=c(0.3,1.0,20),
                    sc=c(3.410213417155656,4.273916906120883,10.818436474120736)),
  bosmina220 = list(tr=readRDS(file.path(DIRB,"mcc_collapsed.rds")), st=c(0.3,1.0,37),
                    sc=c(3.1250226828681691,6.5613566085664425,13.780461556085907)),
  bosmina601 = list(tr=readRDS(file.path(DIRB,"mcc_full.rds")), st=c(0.3,1.0,20),
                    sc=c(1.0007751753063707,62.128037815637931,10.818436474120743)))
rows <- list(); k <- 0
for (nm in names(TREES)) {
  cf <- TREES[[nm]]; tr <- cf$tr
  d1 <- bGMYC4::bgmyc.dataprep(tr); d2 <- prep2(tr); ti <- cf$st[3]
  par <- c(0.3, 1.0, ti); invisible(likE2(par, d2))
  tA <- timeit(function() lik_pkg(par, d1)); tE <- timeit(function() likE2(par, d2))
  say("── ", nm, ": вызов при пороге ", ti, ": A ", round(tA,4), " мс; E2 ", round(tE,4),
      " мс; x", round(tA/tE,2))
  run <- function(dat, lik) {
    set.seed(42); g0 <- gct()
    el <- system.time(r <- suppressMessages(bGMYC4::bgmyc.gibbs(dat, m=M, burnin=0,
                                                                thinning=1, py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=tr$Nnode,
                                                                scale=cf$sc, start=cf$st, likelihood=lik, prior=bGMYC4::bgmyc.prior)),
                      gcFirst=FALSE)[["elapsed"]]
    list(t=el, r=r, gc=gct()-g0)
  }
  tA_c <- numeric(0); tE_c <- numeric(0); gA <- NA_real_; gE <- NA_real_; rA <- rE <- NULL
  for (rp in seq_len(REPS)) {
    a <- run(d1, lik_pkg); tA_c <- c(tA_c, a$t); rA <- a$r; gA <- a$gc
    d2$cache <- new.env(parent=emptyenv())
    assign("built",0L,d2$stat); assign("skipped",0L,d2$stat); assign("build_s",0,d2$stat)
    e <- run(d2, likE2);   tE_c <- c(tE_c, e$t); rE <- e$r; gE <- e$gc
  }
  ok13 <- identical(rA$par[,1:3], rE$par[,1:3]); d4 <- max(abs(rA$par[,4]-rE$par[,4]))
  okac <- identical(rA$accept, rE$accept)
  okpm <- identical(spec.probmat(rA), spec.probmat(rE))
  tabs <- Filter(is.list, as.list(d2$cache))
  mbtab <- sum(vapply(tabs, function(z) as.numeric(object.size(z$cnt)), numeric(1)))/1e6
  mbmat <- as.numeric(object.size(d1$list.i.mat))/1e6
  sp <- median(tA_c)/median(tE_c)
  say("   цепь ", M, ": A ", round(median(tA_c),2), " с (", paste(round(tA_c,2),collapse="/"),
      "); E2 ", round(median(tE_c),2), " с (", paste(round(tE_c,2),collapse="/"), "); x", round(sp,2))
  say("   gc за цепь: A ", round(gA,2), " с; E2 ", round(gE,2),
      " с; построение ", round(get0("build_s",d2$stat),3), " с; таблиц ",
      get0("built",d2$stat), ", пропущено ", get0("skipped",d2$stat),
      "; память ", round(mbtab,1), " / ", round(mbmat,1), " МБ")
  say("   эквивалентность: par[,1:3] ", ok13, "; |Δ logpost| ", format(d4,digits=3),
      "; accept ", okac, "; probmat ", okpm)
  k <- k+1
  rows[[k]] <- data.frame(tree=nm, call_A_ms=tA, call_E_ms=tE, call_x=tA/tE,
                          chain_A=median(tA_c), chain_E=median(tE_c), chain_x=sp, gc_A=gA, gc_E=gE,
                          build_s=get0("build_s",d2$stat), tab_built=get0("built",d2$stat),
                          tab_skipped=get0("skipped",d2$stat), mb_tab=mbtab, mb_mat=mbmat,
                          par123_identical=ok13, logpost_diff=d4, accept_identical=okac, probmat_identical=okpm)
}
res <- do.call(rbind, rows)
write.csv(res, file.path(PD,"step03f.csv"), row.names=FALSE)
say("── Сводка ──")
say(paste(capture.output(print(res[,c("tree","call_x","chain_A","chain_E","chain_x","gc_A","gc_E",
                                      "par123_identical","probmat_identical")],
                               row.names=FALSE, digits=4)), collapse="\n"))
say("Сохранено: step03f.csv, step03f.txt")
writeLines(out, file.path(PD,"step03f.txt"), useBytes=TRUE)