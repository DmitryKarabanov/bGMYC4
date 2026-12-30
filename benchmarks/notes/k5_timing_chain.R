## ══ К5 · Шаг 4b: сквозные парные тайминги bgmyc.singlephy 50k, kappa=0.
## ══ Прогрев 5k в отброс; 3 цикла AB/BA; gc перед плечом; канарейка без RNG.
## ══ Это ТАЙМИНГ, не научный прогон: сходимость не заявляется.
## ══ Артефакт: notes/k5_timing_chain.txt (пишется после каждой фикстуры).
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); BN <- file.path(REPO,"benchmarks","notes")
BM <- file.path(REPO,"benchmarks","bosmina")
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
tc <- read.csv(file.path(SD,"tune_s1a.csv"))
SC <- list(F1_S40_r2   = as.numeric(tc[tc$S == 40, c("scale1","scale2","scale3")]),
           F2_east10_1 = c(3.410213417155656, 4.273916906120883, 10.818436474120736),
           F3_MCC_220  = c(3.1250226829, 6.5613566086, 13.7804615561),
           F4_MCC_601  = c(1.0007751753, 62.1280378156, 10.8184364741))
## scale F2/F3/F4 — паспорт 0.2 (F2 сверен с tune_B1.txt в k5_gates_chain.txt: TRUE).
## Оба плеча получают одно и то же значение; на эквивалентность оно не влияет.
CAN <- matrix(seq_len(40000)/1e4, 200, 200)
canary <- function() system.time(for (i in 1:300) crossprod(CAN))[["elapsed"]]
M <- 50000L; BI <- 5000L; TH <- 50L; WM <- 5000L; WBI <- 500L; CYC <- 3L
cans <- numeric(0); fg <- file.path(BN,"k5_timing_chain.txt"); lastB <- NULL
say("К5 тайминги 4b | ", format(Sys.time()), " | mcmc ", M, " burnin ", BI, " thinning ", TH,
    " | прогрев ", WM, " в отброс | циклов ", CYC, " | kappa=0 | seed 42")
for (nm in names(fx)) {
  tr <- fx[[nm]]; sc <- SC[[nm]]; stopifnot(length(sc) == 3L, all(sc > 0))
  t0 <- as.integer(round(tr$Nnode * 0.35))
  runA <- function(m, bi) { set.seed(42)
    suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = bi, thinning = TH,
                                     py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                     scale = sc, start = c(1, 1, t0), likelihood = function(p, d) A$lik_ps(p, d, 0))) }
  runB <- function(m, bi) { f <- ps_lik(0, A$lik_ps); set.seed(42)
  r <- suppressMessages(bgmyc.singlephy(tr, mcmc = m, burnin = bi, thinning = TH,
                                        py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                        scale = sc, start = c(1, 1, t0), likelihood = f))
  lastB <<- ps_stat(f); r }
  tprep <- median(replicate(3, system.time(bgmyc.dataprep(tr))[["elapsed"]]))
  cat(nm, ": прогрев...\n"); invisible(runA(WM, WBI)); invisible(runB(WM, WBI))
  ta <- numeric(CYC); tb <- numeric(CYC); ips <- logical(CYC)
  for (cy in seq_len(CYC)) {
    cans <- c(cans, canary())
    if (cy %% 2 == 1) {
      cat(nm, " цикл ", cy, ": A...\n"); invisible(gc()); ta[cy] <- system.time(rA <- runA(M, BI))[["elapsed"]]
      cat(nm, " цикл ", cy, ": B...\n"); invisible(gc()); tb[cy] <- system.time(rB <- runB(M, BI))[["elapsed"]]
    } else {
      cat(nm, " цикл ", cy, ": B...\n"); invisible(gc()); tb[cy] <- system.time(rB <- runB(M, BI))[["elapsed"]]
      cat(nm, " цикл ", cy, ": A...\n"); invisible(gc()); ta[cy] <- system.time(rA <- runA(M, BI))[["elapsed"]]
    }
    ips[cy] <- identical(unname(rA[["par"]][, 1:3]), unname(rB[["par"]][, 1:3]))
  }
  say(nm, ": A медиана ", sprintf("%.1f", median(ta)), " с | B медиана ", sprintf("%.1f", median(tb)), " с",
      " | B/A по циклам ", paste(sprintf("%.4f", tb/ta), collapse=" "),
      " | медиана отношений ", sprintf("%.4f", median(tb/ta)),
      " | ускорение ", sprintf("%.2fx", median(ta)/median(tb)),
      " | par identical ", all(ips))
  say("   A, с: ", paste(sprintf("%.1f", ta), collapse=" "),
      " | B, с: ", paste(sprintf("%.1f", tb), collapse=" "),
      " | dataprep ", sprintf("%.2f", tprep), " с (", sprintf("%.1f", 100*tprep/median(tb)), "% плеча B)",
      " | accept ", paste(sprintf("%.3f", rB[["accept"]]), collapse="/"),
      " | t med ", median(rB[["par"]][, 3]),
      " | уник.порогов ", length(unique(as.integer(rB[["par"]][, 3]))))
  say("   кэш B: built ", lastB$built, " hit ", lastB$hit, " fb ", lastB$fb, " rebuild ", lastB$rebuild,
      " bytes ", lastB$bytes,
      " | проекция 200k: A ", sprintf("%.0f", 4*median(ta)), " с, B ",
      sprintf("%.0f", 4*(median(tb) - tprep) + tprep), " с")
  writeLines(LOG$lines, fg, useBytes = TRUE)
  invisible(gc())
}
say("канарейка: min ", sprintf("%.3f", min(cans)), " max ", sprintf("%.3f", max(cans)),
    " max/min ", sprintf("%.2f", max(cans)/min(cans)),
    " | ТРЕВОГА (>1.5): ", max(cans)/min(cans) > 1.5)
writeLines(LOG$lines, fg, useBytes = TRUE)