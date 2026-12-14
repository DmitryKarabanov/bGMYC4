# ══ 2.2d · Ярус 1: ВОЗОБНОВЛЕНИЕ после обрыва (перезагрузка Windows) ══════
# Дизайн, ворота и пороги материальности НЕ ИЗМЕНЕНЫ.
# Завершённые цепи читаются из m22d/; отсутствующие считаются заново.
# CSV пишется после КАЖДОЙ ячейки. Порядок ячеек не влияет: seed на ячейку.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
BD <- file.path(REPO,"benchmarks","baseline"); BOS <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
stopifnot(requireNamespace("aricode", quietly = TRUE))
source(file.path(SD,"simulate.R"), encoding = "UTF-8")
LOG <- file.path(SD,"step22d.txt")
if (file.exists(LOG)) file.copy(LOG, file.path(SD,"step22d_interrupted.txt"), overwrite = TRUE)
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.2d ярус 1 (возобновление). Старт: ", format(Sys.time()),
    " | пакет ", as.character(packageVersion("bGMYC4")))

cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  all(c(".ess_bulk",".rhat",".chain_quantities") %in% ls(asNamespace("bGMYC4"), all.names = TRUE)) })
parallel::stopCluster(cl0); stopifnot(isTRUE(okw[[1]])); say("Воркер: OK")

GRID <- expand.grid(py2 = c(1.2,1.5,2,3), pc2 = c(1.5,2,3), KEEP.OUT.ATTRS = FALSE)
BASE <- c(py2 = 1.5, pc2 = 2)
HARD <- c("py","pc","threshold","logpost"); TAILQ <- c("py","pc","logpost")
tune <- read.csv(file.path(SD,"tune_s1a.csv"))
dir.create(file.path(SD,"m22d"), showWarnings = FALSE)

cl2lab <- function(cl, labs) { v <- setNames(rep(NA_integer_, length(labs)), labs)
for (i in seq_along(cl)) v[cl[[i]]] <- i
stopifnot(!anyNA(v), length(unique(v)) == length(cl)); v }
vi_ari <- function(a, b) { H <- aricode::entropy(a, b)
c(VI = 2*H$UV - H$U - H$V, ARI = aricode::ARI(a, b)) }
pair_f1 <- function(truth, pred) {
  tb <- as.numeric(table(truth)); pb <- as.numeric(table(pred))
  both <- as.numeric(table(paste(truth, pred, sep = "\r")))
  tp <- sum(choose(both,2)); pp <- sum(choose(pb,2)); ap <- sum(choose(tb,2))
  if (pp == 0 || ap == 0) return(NA_real_)
  pr <- tp/pp; rc <- tp/ap; if (pr + rc == 0) return(0); 2*pr*rc/(pr+rc) }
gates_of <- function(cv) {
  rh <- cv$rhat[HARD]; bu <- cv$ess_bulk[HARD]; ta <- cv$ess_tail[TAILQ]
  bad <- sum(rh >= 1.01, na.rm = TRUE) + sum(bu < 400, na.rm = TRUE) +
    sum(ta < 400, na.rm = TRUE) + sum(is.na(rh)) + sum(is.na(bu))
  list(fails = bad, rhat_max = max(rh, na.rm = TRUE), bulk_min = min(bu, na.rm = TRUE)) }
metrics <- function(pl, tr, truth = NULL, cv = NULL) {
  tv <- pl$par[,3]; pm <- spec.probmat(pl)
  labs <- rownames(pm); cl <- suppressWarnings(bgmyc.point(pm, 0.5))
  lab <- cl2lab(cl, labs); s <- summary(pl)
  g <- if (!is.null(cv)) gates_of(cv) else list(fails = NA_integer_, rhat_max = NA_real_, bulk_min = NA_real_)
  list(t_mean = mean(tv), t_med = stats::median(tv), t_sd = stats::sd(tv),
       hpd = hpd_discrete(tv), py_mean = mean(pl$par[,1]), pc_mean = mean(pl$par[,2]),
       pc = s$prior_check, lines = length(cl), pm = pm, lab = lab,
       F1 = if (is.null(truth)) NA_real_ else pair_f1(truth[labs], lab),
       fails = g$fails, rhat_max = g$rhat_max, bulk_min = g$bulk_min) }
cmp <- function(m, b) {
  d <- m$pm - b$pm; va <- vi_ari(m$lab, b$lab)
  dl <- m$lines - b$lines; df1 <- m$F1 - b$F1
  mat <- (abs(dl) >= 3) || (va[["VI"]] >= 0.15) || (max(abs(d)) >= 0.05) ||
    (!is.na(df1) && df1 <= -0.02)
  c(dLines = dl, VI = unname(va[["VI"]]), ARI = unname(va[["ARI"]]),
    dPMmax = max(abs(d)), dPMmean = mean(abs(d)), dF1 = df1,
    material = mat, tier2 = mat || isTRUE(m$fails > 0)) }

DS <- list()
for (S in c(20L,40L,60L)) for (r in 1:2) {
  s <- sim_s1a(S, seed = 1000L*S + r)
  DS[[sprintf("S%d_r%d", S, r)]] <- list(tree = s$tree, truth = s$truth,
                                         scale = as.numeric(tune[tune[["S"]] == S, c("scale1","scale2","scale3")]),
                                         args = list(mcmc=50000, burnin=5000, thinning=50, nchains=4L, seed=42, cores=4L),
                                         base_file = file.path(SD,"m21e",sprintf("chains_S%d_r%d.rds", S, r)), local = FALSE) }
for (tg in c("220","601")) {
  sn <- readRDS(file.path(BD, paste0("B2_MCC_", tg, ".rds")))
  tr <- readRDS(file.path(BOS, if (tg == "220") "mcc_collapsed.rds" else "mcc_full.rds"))
  stopifnot(setequal(tr$tip.label, rownames(sn$probmat)))
  a <- sn$meta$args
  DS[[paste0("MCC_", tg)]] <- list(tree = tr, truth = NULL, scale = sn$meta$scale,
                                   args = list(mcmc=a$mcmc, burnin=a$burnin, thinning=a$thinning,
                                               nchains=a$nchains, seed=a$seed, cores=a$cores), snap = sn, local = TRUE) }

rows <- list(); k <- 0L; ALL <- list(); t0 <- Sys.time(); n_cache <- 0L; n_new <- 0L
for (nm in names(DS)) {
  d <- DS[[nm]]; say("\n══ ", nm, " (типсов ", ape::Ntip(d$tree), ") ══")
  if (!is.null(d$base_file) && file.exists(d$base_file)) {
    chb <- readRDS(d$base_file)
    b <- metrics(bgmyc.pool(chb), d$tree, d$truth, bgmyc.convergence(chb)); say("  база: цепи m21e")
  } else if (!is.null(d$snap)) {
    sn <- d$snap; a <- sn$meta$args
    plb <- structure(list(par = sn$par, accept = sn$summary$accept,
                          priors = c(py1=a$py1, py2=a$py2, pc1=a$pc1, pc2=a$pc2, t1=a$t1,
                                     t2=ape::Ntip(d$tree)-1L), tree = d$tree, mrca = NULL), class = "singlebgmyc")
    b <- metrics(plb, d$tree, NULL, sn$conv); say("  база: слепок B2_MCC")
  } else {
    chb <- suppressMessages(suppressWarnings(bgmyc.chains(d$tree, mcmc=d$args$mcmc,
                                                          burnin=d$args$burnin, thinning=d$args$thinning, py1=0, py2=BASE[["py2"]],
                                                          pc1=0, pc2=BASE[["pc2"]], t1=2, t2=NULL, scale=d$scale, start=NULL,
                                                          nchains=d$args$nchains, seed=d$args$seed, cores=d$args$cores, dispersed=TRUE)))
    b <- metrics(bgmyc.pool(chb), d$tree, d$truth, bgmyc.convergence(chb)); say("  база: пересчёт") }
  say(sprintf("  база: линий %d | t %.2f | F1 %s | провалов ворот %s",
              b$lines, b$t_mean, ifelse(is.na(b$F1),"—",sprintf("%.4f",b$F1)), b$fails))
  for (i in seq_len(nrow(GRID))) {
    p2 <- GRID$py2[i]; c2 <- GRID$pc2[i]
    isb <- (p2 == BASE[["py2"]] && c2 == BASE[["pc2"]])
    tag <- sprintf("py%.1f_pc%.1f", p2, c2)
    cf <- file.path(SD,"m22d", paste0(if (d$local) "local_" else "", nm,"_",tag,".rds"))
    if (isb) { m <- b; src <- "база" } else {
      ch <- if (file.exists(cf)) tryCatch(readRDS(cf), error = function(e) NULL) else NULL
      if (!is.null(ch)) { src <- "кэш"; n_cache <- n_cache + 1L } else {
        ch <- suppressMessages(suppressWarnings(bgmyc.chains(d$tree, mcmc=d$args$mcmc,
                                                             burnin=d$args$burnin, thinning=d$args$thinning, py1=0, py2=p2, pc1=0, pc2=c2,
                                                             t1=2, t2=NULL, scale=d$scale, start=NULL, nchains=d$args$nchains,
                                                             seed=d$args$seed, cores=d$args$cores, dispersed=TRUE)))
        saveRDS(ch, cf); src <- "новая"; n_new <- n_new + 1L }
      m <- metrics(bgmyc.pool(ch), d$tree, d$truth, bgmyc.convergence(ch)) }
    cc <- cmp(m, b); ALL[[paste(nm, tag)]] <- m; k <- k + 1L
    rows[[k]] <- data.frame(dataset = nm, py2 = p2, pc2 = c2, baseline = isb, source = src,
                            lines = m$lines, t_mean = m$t_mean, t_med = m$t_med, t_sd = m$t_sd,
                            hpd_lo = m$hpd[1], hpd_hi = m$hpd[2], py_mean = m$py_mean, pc_mean = m$pc_mean,
                            py_contr = m$pc$py$contraction, py_absW = m$pc$py$post_width95, py_relW = m$pc$py$rel_width95,
                            pc_contr = m$pc$pc$contraction, pc_absW = m$pc$pc$post_width95,
                            F1 = m$F1, gate_fails = m$fails, rhat_max = m$rhat_max, bulk_min = m$bulk_min,
                            dLines = cc[["dLines"]], VI = cc[["VI"]], ARI = cc[["ARI"]],
                            dPMmax = cc[["dPMmax"]], dPMmean = cc[["dPMmean"]], dF1 = cc[["dF1"]],
                            material = cc[["material"]], tier2 = cc[["tier2"]], stringsAsFactors = FALSE)
    write.csv(do.call(rbind, rows), file.path(SD,"s22_prior_grid.csv"), row.names = FALSE)
    say(sprintf("  %s [%s]: линий %2d | t %6.2f | py %.3f (сж %.3f) | F1 %s | ворот %s | dLines %+d VI %.3f dPM %.4f%s",
                tag, src, m$lines, m$t_mean, m$py_mean, m$pc$py$contraction,
                ifelse(is.na(m$F1),"—",sprintf("%.4f",m$F1)), m$fails,
                cc[["dLines"]], cc[["VI"]], cc[["dPMmax"]],
                if (cc[["tier2"]]) "  <-- ЯРУС 2" else "")) } }

D <- do.call(rbind, rows)
write.csv(D, file.path(SD,"s22_prior_grid.csv"), row.names = FALSE)
saveRDS(ALL, file.path(SD,"local_s22_metrics.rds"))
say("\n══ ИТОГ ЯРУСА 1 ══")
say("ячеек из кэша ", n_cache, "; досчитано ", n_new)
for (nm in names(DS)) { z <- D[D[["dataset"]] == nm & !D[["baseline"]], ]
say(nm, ": материальных ", sum(z[["material"]]), "/", nrow(z),
    "; провалов ворот ", sum(z[["gate_fails"]] > 0, na.rm = TRUE),
    "; в ярус 2: ", paste(z[["py2"]][z[["tier2"]]], z[["pc2"]][z[["tier2"]]],
                          sep = "/", collapse = " ")) }
say("Время: ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " мин")
say("ГОТОВО: ", format(Sys.time()))