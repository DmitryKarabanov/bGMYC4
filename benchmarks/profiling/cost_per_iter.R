## ══ 0.3 · 3.5.7. Стоимость итерации по размерам (для бюджета 0.5) ══
REPO <- "C:/GEN/bGMYC4"; PD <- file.path(REPO,"benchmarks","profiling")
DIRB <- file.path(REPO,"benchmarks","bosmina")
suppressPackageStartupMessages(library(bGMYC4)); data(east10, package="bGMYC4")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
b <- east10[[1]]
TREES <- list(
  east10_10  = list(tr = ape::keep.tip(b, b$tip.label[1:10]),  t0 = 3),
  east10_50  = list(tr = ape::keep.tip(b, b$tip.label[1:50]),  t0 = 8),
  east10_200 = list(tr = ape::keep.tip(b, b$tip.label[1:200]), t0 = 20),
  bosmina220 = list(tr = readRDS(file.path(DIRB,"mcc_collapsed.rds")), t0 = 37),
  bosmina601 = list(tr = readRDS(file.path(DIRB,"mcc_full.rds")),      t0 = 20))
rows <- list(); k <- 0
for (nm in names(TREES)) {
  tr <- TREES[[nm]]$tr; NN <- tr$Nnode
  d <- bgmyc.dataprep(tr)
  t_dp <- median(replicate(3, system.time(invisible(bgmyc.dataprep(tr)),
                                          gcFirst = FALSE)[["elapsed"]]))
  sc <- c(3, 5, max(1, round(NN/20)))
  st <- c(0.3, 1.0, max(2, min(NN, TREES[[nm]]$t0)))
  chain <- function(lik, m) { set.seed(42)
    system.time(invisible(suppressMessages(bgmyc.gibbs(d, m = m, burnin = 0,
                                                       thinning = 1, py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NN,
                                                       scale = sc, start = st, likelihood = lik, prior = bgmyc.prior))),
                gcFirst = FALSE)[["elapsed"]] }
  meas <- function(lik) {
    m <- 500L
    repeat {
      el <- chain(lik, m)
      if (el >= 0.5 || m >= 200000L) break
      m <- as.integer(min(200000, max(2*m, ceiling(m * 0.6 / max(el, 1e-3)))))
    }
    ts <- replicate(2, chain(lik, m) / m)
    c(ms = 1000 * median(ts), m = m)
  }
  A <- meas(bgmyc.lik); F <- meas(bgmyc.lik_fast)
  k <- k + 1
  rows[[k]] <- data.frame(tree = nm, tips = length(tr$tip.label), Nnode = NN,
                          dataprep_s = t_dp, m_default = unname(A["m"]), ms_default = unname(A["ms"]),
                          m_fast = unname(F["m"]), ms_fast = unname(F["ms"]),
                          speedup = unname(A["ms"] / F["ms"]))
  say("── ", nm, ": ", length(tr$tip.label), " типсов; dataprep ", round(t_dp, 4),
      " с; умолчание ", round(A["ms"], 4), " мс/итер (m=", A["m"], "); быстрый ",
      round(F["ms"], 4), " мс/итер (m=", F["m"], "); x", round(A["ms"]/F["ms"], 2))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(PD, "cost_per_iter.csv"), row.names = FALSE)
say(paste(capture.output(print(res, row.names = FALSE, digits = 4)), collapse = "\n"))
writeLines(out, file.path(PD, "step03h.txt"), useBytes = TRUE)