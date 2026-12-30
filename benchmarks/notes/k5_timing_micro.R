## ══ К5 · Шаг 4a ред.2: парные тайминги, ярусы warm per-call и cold build.
## ══ Причина ред.2: таймер квантован ~10 мс; в ред.1 плечи B были 30–140 мс (3–14 тиков).
## ══ Теперь каждое плечо >= 2 с, время нормируется на вызов; cold build x10.
## ══ Ротация AB/BA, gc, прогрев в отброс, канарейка без RNG — по объявленному протоколу.
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); BN <- file.path(REPO,"benchmarks","notes")
BM <- file.path(REPO,"benchmarks","bosmina"); BD <- file.path(REPO,"benchmarks","baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
source(file.path(SD,"ps_lib.R"))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); LOG$lines <- c(LOG$lines,s) }
A <- readRDS(file.path(SD,"local_k5_A_lik_ps.rds"))
FX <- new.env(parent = globalenv()); source(file.path(SD,"fixture_lib.R"), local = FX)
data(east10, package = "bGMYC4", envir = environment())
fx <- list(F1_S40_r2 = FX$get_tree(FX$unwrap_chains(readRDS(file.path(SD,"m21e","chains_S40_r2.rds")))),
           F2_east10_1 = east10[[1]])
if (file.exists(file.path(BM,"mcc_collapsed.rds"))) fx$F3_MCC_220 <- readRDS(file.path(BM,"mcc_collapsed.rds"))
if (file.exists(file.path(BM,"mcc_full.rds")))      fx$F4_MCC_601 <- readRDS(file.path(BM,"mcc_full.rds"))
par_src <- list(F1_S40_r2 = file.path(SD,"local_s24e_chains_S40_r2_k0_200k.rds"),
                F2_east10_1 = file.path(BD,"B1_east10.rds"),
                F3_MCC_220 = file.path(BD,"B2_MCC_220.rds"),
                F4_MCC_601 = file.path(BD,"B2_MCC_601.rds"))
get_par <- function(nm) {
  p <- par_src[[nm]]
  if (nm == "F1_S40_r2" && !file.exists(p)) p <- file.path(SD,"m21e","chains_S40_r2.rds")
  if (!file.exists(p)) return(NULL)
  o <- readRDS(p)
  if (is.matrix(o)) return(o)
  if (is.list(o) && "par" %in% names(o)) {
    q <- o[["par"]]
    if (is.matrix(q)) return(q)
    if (is.list(q) && length(q) && is.matrix(q[[1L]])) return(q[[1L]])
    return(NULL)
  }
  ch <- tryCatch(FX$unwrap_chains(o), error = function(e) NULL)
  if (!is.null(ch)) return(do.call(rbind, lapply(ch, function(r) r[["par"]])))
  NULL
}
CAN <- matrix(seq_len(40000)/1e4, 200, 200)
canary <- function() system.time(for (i in 1:300) crossprod(CAN))[["elapsed"]]
NC <- 5L; NMAX <- 2000L; TARGET <- 2.0; CBREP <- 10L; cans <- numeric(0)
say("К5 тайминги 4a ред.2 | ", format(Sys.time()), " | циклов ", NC,
    " | цель плеча ", TARGET, " с | cold build x", CBREP, " | kappa=0")
for (nm in names(fx)) {
  P <- get_par(nm)
  if (is.null(P)) { say(nm, ": нет замороженных par — пропускаю"); next }
  tr <- fx[[nm]]; dat <- bgmyc.dataprep(tr)
  idx <- as.integer(round(seq(1, nrow(P), length.out = min(NMAX, nrow(P)))))
  Pm <- P[idx, 1:3, drop = FALSE]; NP <- nrow(Pm); k <- 0
  f <- ps_lik(k, A$lik_ps)
  uts <- unique(as.integer(Pm[, 3]))
  for (ti in uts) .ps_tab(dat, ti, environment(f)$cache)      # прогрев кэша вне замера
  runA <- function() { s <- 0; for (i in seq_len(NP)) s <- s + A$lik_ps(Pm[i, ], dat, k); s }
  runB <- function() { s <- 0; for (i in seq_len(NP)) s <- s + f(Pm[i, ], dat); s }
  invisible(gc()); invisible(runA()); invisible(runB())        # прогрев в отброс
  invisible(gc()); tA1 <- system.time(runA())[["elapsed"]]
  invisible(gc()); tB1 <- system.time(runB())[["elapsed"]]
  RA <- min(500L, max(1L, as.integer(ceiling(TARGET / max(tA1, 0.01)))))
  RB <- min(500L, max(1L, as.integer(ceiling(TARGET / max(tB1, 0.01)))))
  repA <- function() { s <- 0; for (r in seq_len(RA)) s <- s + runA(); s }
  repB <- function() { s <- 0; for (r in seq_len(RB)) s <- s + runB(); s }
  ta <- numeric(NC); tb <- numeric(NC)
  for (cy in seq_len(NC)) {
    cans <- c(cans, canary())
    if (cy %% 2 == 1) {
      invisible(gc()); ta[cy] <- system.time(repA())[["elapsed"]]
      invisible(gc()); tb[cy] <- system.time(repB())[["elapsed"]]
    } else {
      invisible(gc()); tb[cy] <- system.time(repB())[["elapsed"]]
      invisible(gc()); ta[cy] <- system.time(repA())[["elapsed"]]
    }
  }
  au <- ta / (NP * RA) * 1e6; bu <- tb / (NP * RB) * 1e6      # мкс на вызов
  dmax <- 0; nfin <- 0L                                      # сверка ВНЕ замера
  for (i in seq_len(NP)) {
    a <- A$lik_ps(Pm[i, ], dat, k); b <- f(Pm[i, ], dat)
    if (!identical(is.finite(a), is.finite(b))) nfin <- nfin + 1L
    if (is.finite(a) && is.finite(b)) dmax <- max(dmax, abs(a - b))
  }
  tbld <- numeric(3); torc <- numeric(3)
  for (r in 1:3) {
    invisible(gc()); tbld[r] <- system.time(for (q in seq_len(CBREP)) for (ti in uts) .ps_build(dat, ti))[["elapsed"]]
    invisible(gc()); torc[r] <- system.time(for (q in seq_len(CBREP)) for (ti in uts) A$lik_ps(c(1,1,ti), dat, k))[["elapsed"]]
  }
  st <- ps_stat(f)
  say(nm, ": N=", NP, " | повторов A/B ", RA, "/", RB, " | уник.порогов ", length(uts),
      " | A ", sprintf("%.1f", median(au)), " мкс/вызов | B ", sprintf("%.1f", median(bu)), " мкс/вызов",
      " | B/A по циклам ", paste(sprintf("%.3f", bu/au), collapse=" "),
      " | медиана отношений ", sprintf("%.3f", median(bu/au)),
      " | отношение медиан ", sprintf("%.3f", median(bu)/median(au)),
      " | ускорение ", sprintf("%.2fx", median(au)/median(bu)))
  say("   плечи A, с: ", paste(sprintf("%.2f", ta), collapse=" "),
      " | B, с: ", paste(sprintf("%.2f", tb), collapse=" "),
      " | min плечо ", sprintf("%.2f", min(c(ta, tb))), " с")
  say("   cold build: ", sprintf("%.2f", 1000*median(tbld)/(CBREP*length(uts))), " мс/порог",
      " | оракул ", sprintf("%.2f", 1000*median(torc)/(CBREP*length(uts))), " мс/вызов",
      " | build/oracle ", sprintf("%.2f", median(tbld)/median(torc)),
      " | кэш tables ", st$tables, " bytes ", st$bytes, " fb ", st$fb, " rebuild ", st$rebuild)
  say("   сверка вне замера: max|dlogL| ", sprintf("%.3e", dmax), " | несовпадений конечности ", nfin)
  rm(dat, Pm, P); invisible(gc())
}
say("канарейка: min ", sprintf("%.3f", min(cans)), " max ", sprintf("%.3f", max(cans)),
    " max/min ", sprintf("%.2f", max(cans)/min(cans)),
    " | ТРЕВОГА (>1.5): ", max(cans)/min(cans) > 1.5)
writeLines(LOG$lines, file.path(BN,"k5_timing_micro.txt"), useBytes = TRUE)