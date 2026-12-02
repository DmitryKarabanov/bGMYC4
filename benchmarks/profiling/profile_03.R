## ══ 0.3 · Шаг 3.1. Измерение стоимости и профиль ══════════════════
REPO <- "C:/GEN/bGMYC4"; PD <- file.path(REPO, "benchmarks", "profiling")
DIRB <- file.path(REPO, "benchmarks", "bosmina")
dir.create(PD, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(bGMYC4)); data(east10, package = "bGMYC4")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }

base <- east10[[1]]
Trees <- list(east10_10  = ape::keep.tip(base, base$tip.label[1:10]),
              east10_50  = ape::keep.tip(base, base$tip.label[1:50]),
              east10_200 = ape::keep.tip(base, base$tip.label[1:200]),
              bosmina220 = readRDS(file.path(DIRB, "mcc_collapsed.rds")),
              bosmina601 = readRDS(file.path(DIRB, "mcc_full.rds")))

say("H6: typeof(body(bgmyc.lik)) = ", typeof(body(bgmyc.lik)),
    " ; bgmyc.gibbs = ", typeof(body(bgmyc.gibbs)), "  (bytecode => cmpfun даст ноль)")

## gibbs НЕ умеет t2=NULL/start=NULL — задаём явно, формулой как в singlephy
mk <- function(NN) list(t2 = NN,
                        start = c(max(1e-3, 1.5/2), max(1e-3, 2/2), round(max(2, (2 + NN)/2))),
                        scale = c(3, 5, max(1, round(NN/20))))

COLS <- c("tree","tips","Nnode","frac","threshold","n_species","nrow","density",
          "t_lik_ms","t_prep_s","t_iter_ms","t_checkrates_s","lik_calls_per_iter")
rows <- list(); k <- 0
push <- function(d) { d[setdiff(COLS, names(d))] <- NA_real_; k <<- k + 1; rows[[k]] <<- d[, COLS] }

for (nm in names(Trees)) {
  tr <- Trees[[nm]]
  ok <- try(bGMYC4::bgmyc.dataprep(tr), silent = TRUE)
  if (inherits(ok, "try-error")) { say("!! ", nm, " не прошёл dataprep — пропускаю"); next }
  dat <- ok; nt <- length(tr$tip.label); NN <- tr$Nnode; P <- mk(NN)
  t_prep <- median(replicate(3, system.time(bGMYC4::bgmyc.dataprep(tr))[["elapsed"]]))
  say("── ", nm, ": ", nt, " типсов, Nnode=", NN, "; dataprep ", round(t_prep, 4), " с",
      "; scale=", paste(P$scale, collapse="/"), "; start=", paste(P$start, collapse="/"))
  
  for (f in c(0.1, 0.25, 0.5, 0.75, 0.9)) {
    ti <- max(2L, as.integer(round(f * NN))); n <- dat$n[[ti]]; mat <- dat$list.i.mat[[ti]]
    st <- c(0.3, 1.0, ti)
    pilot <- system.time(for (i in 1:50) bGMYC4::bgmyc.lik(st, dat))[["elapsed"]] / 50
    N <- max(200L, min(200000L, as.integer(0.4 / max(pilot, 1e-7))))
    el <- system.time(for (i in 1:N) bGMYC4::bgmyc.lik(st, dat))[["elapsed"]]
    push(data.frame(tree = nm, tips = nt, Nnode = NN, frac = f, threshold = ti,
                    n_species = n, nrow = nrow(mat), density = mean(mat != 0),
                    t_lik_ms = 1000 * el / N, t_prep_s = t_prep))
  }
  
  gibbs <- function(m, lik) suppressMessages(bGMYC4::bgmyc.gibbs(dat, m = m, burnin = 0,
                                                                 thinning = 1, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = P$t2,
                                                                 scale = P$scale, start = P$start, likelihood = lik, prior = bGMYC4::bgmyc.prior))
  
  cnt <- 0L                                   # структура: вызовы lik (НЕ в timed-прогоне)
  lik_count <- function(params, data) { cnt <<- cnt + 1L; bGMYC4::bgmyc.lik(params, data) }
  invisible(gibbs(200, lik_count)); cpi <- cnt / 200
  
  tm <- system.time(r <- gibbs(200, bGMYC4::bgmyc.lik))[["elapsed"]]; t_iter <- tm / 200
  say("   MCMC 200: ", round(tm, 3), " с; на итерацию ", round(1000 * t_iter, 3),
      " мс; вызовов lik/итерацию ", round(cpi, 2))
  t_cr <- system.time(invisible(suppressMessages(bGMYC4::checkrates(r))))[["elapsed"]]
  say("   checkrates(200 выборок): ", round(t_cr, 3), " с")
  
  ti <- max(2L, as.integer(round(0.5 * NN))); n <- dat$n[[ti]]; sn <- dat$list.s.nod[[ti]]
  say("   H5: порог ", ti, ": числитель коалесценции = ", sum(sn[1:n, , drop = FALSE]),
      ", Юла = ", sum(sn[n + 1, ]), " — параметры в них не входят (константы на порог)")
  
  push(data.frame(tree = nm, tips = nt, Nnode = NN, t_prep_s = t_prep,
                  t_iter_ms = 1000 * t_iter, t_checkrates_s = t_cr, lik_calls_per_iter = cpi))
  
  pf <- file.path(PD, paste0("rprof_", nm, ".out"))
  utils::Rprof(pf, interval = 0.01, line.profiling = TRUE)
  invisible(gibbs(2000, bGMYC4::bgmyc.lik))
  utils::Rprof(NULL)
  s <- utils::summaryRprof(pf, lines = "both")
  say("   профиль по функциям (total.time, с):")
  tt <- head(s$by.total, 8); say(paste0("     ", rownames(tt), "  ", round(tt$total.time, 2)))
  if (!is.null(s$by.line) && nrow(s$by.line)) {
    tl <- head(s$by.line, 8); say("   профиль по строкам (total.time, с):")
    say(paste0("     ", rownames(tl), "  ", round(tl$total.time, 2)))
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(PD, "timings_03.csv"), row.names = FALSE)
writeLines(out, file.path(PD, "step03a.txt"), useBytes = TRUE)
say("Сохранено: timings_03.csv, step03a.txt, rprof_*.out")
print(res[, c("tree","tips","frac","n_species","density","t_lik_ms")], row.names = FALSE)