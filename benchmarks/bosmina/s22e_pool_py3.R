# ══ 2.2e · Тип D2: замыкание оси py2 на пуле (py2 = 3.0) ══════════════════
# Объявлено ДО прогона. Критерии как в типе D. База — из слепка + локальных
# деревьев, СТРАЖ: probmat identical. Предупреждение gibbs о py2>2 ожидаемо.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
BD <- file.path(REPO,"benchmarks","baseline"); BOS <- file.path(REPO,"benchmarks","bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
stopifnot(requireNamespace("aricode", quietly = TRUE))
LOG <- file.path(BOS,"step22e_pool_py3.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.2e тип D2 (py2=3 на пуле). Старт: ", format(Sys.time()),
    " | пакет ", as.character(packageVersion("bGMYC4")))
dir.create(file.path(SD,"m22e"), showWarnings = FALSE)

cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  all(c(".tip_descendants",".threshold_clusters",".vi") %in%
        ls(asNamespace("bGMYC4"), all.names = TRUE)) })
parallel::stopCluster(cl0); stopifnot(isTRUE(okw[[1]])); say("Воркер: OK")

ball_r <- function(vi, w, level = 0.95) { o <- order(vi); cw <- cumsum(w[o])
k <- which(cw >= level)[1L]; if (is.na(k)) k <- length(o); vi[o][k] }
wquant <- function(x, w, probs) { x <- as.numeric(x); o <- order(x); cw <- cumsum(w[o])
vapply(probs, function(p) { i <- which(cw >= p)[1L]
if (is.na(i)) i <- length(o); x[o][i] }, numeric(1)) }
vi_ari <- function(a, b) { H <- aricode::entropy(a, b)
c(VI = 2*H$UV - H$U - H$V, ARI = aricode::ARI(a, b)) }

summ_pool <- function(res) {
  th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE)
  pm <- spec.probmat(res); p <- bgmyc.partitions(res); m <- bgmyc.median(p)
  k <- apply(p$partitions, 1L, max)
  list(pm = pm, part = m$partition, lines = m$n_clusters, prob = m$probability,
       evi = m$expected_vi, r95 = ball_r(m$vi, p$weights), U = p$n_unique,
       cand = m$candidates, exact = m$exact, t_mean = mean(th),
       t_med = stats::median(th), hpd = hpd_discrete(th), n = length(th),
       kq = wquant(k, p$weights, c(0.025, 0.5, 0.975)), kmax = max(k),
       w_big = sum(p$weights[k > 100])) }
fmt <- function(z, tag) say(sprintf(
  "%s: линий %d | U %d | канд. %d%s | mean t %.3f | HPD [%d,%d] | expVI %.4f | r95 %.4f | вес мед. %.6f | линии 2.5/50/97.5: %d/%d/%d | max k %d | масса k>100 %.5f",
  tag, z$lines, z$U, z$cand, if (z$exact) " (exact)" else " (top-K)", z$t_mean,
  z$hpd[1], z$hpd[2], z$evi, z$r95, z$prob,
  as.integer(z$kq[1]), as.integer(z$kq[2]), as.integer(z$kq[3]), z$kmax, z$w_big))

sn <- readRDS(file.path(BD,"B2_100_hap.rds")); a <- sn$meta$args
trs <- readRDS(file.path(BOS,"trees_collapsed_800.rds"))
idx <- sn$meta$idx100; stopifnot(length(idx) == sn$meta$n_trees)
trees <- trs[idx]; nt <- length(trees)
pri <- c(py1=a$py1, py2=a$py2, pc1=a$pc1, pc2=a$pc2, t1=a$t1, t2=ape::Ntip(trees[[1]])-1L)

BF <- file.path(SD,"m22e","local_B2_100_hap_base_summary.rds")
b <- if (file.exists(BF)) tryCatch(readRDS(BF), error = function(e) NULL) else NULL
if (!is.null(b) && is.null(b$kq)) b <- NULL
if (is.null(b)) {
  res_b <- lapply(seq_len(nt), function(i) { tr <- trees[[i]]
  structure(list(par = sn$par[[i]],
                 accept = as.numeric(sn$summary$per_tree[i, c("acc_py","acc_pc","acc_th")]),
                 tree = tr, mrca = bgmyc.dataprep(tr)$mrca.nodes, priors = pri),
            class = "singlebgmyc") })
  class(res_b) <- "multibgmyc"
  pm_chk <- spec.probmat(res_b)
  dmax <- max(abs(pm_chk - sn$probmat[rownames(pm_chk), colnames(pm_chk)]))
  say("СТРАЖ базы: max|probmat - слепок| = ", format(dmax, digits = 3),
      "; identical = ", identical(pm_chk, sn$probmat))
  stopifnot(dmax == 0)
  b <- summ_pool(res_b); saveRDS(b, BF)
} else say("База: сводка из кэша")
stopifnot(b$lines == 36, b$U == 3091)
fmt(b, "БАЗА py1.5"); say("Якоря 2.1g сошлись (36 линий, U=3091)")

p2 <- 3.0; tag <- sprintf("py%.1f", p2)
cf <- file.path(SD,"m22e", paste0("local_B2_100_hap_", tag, ".rds"))
res <- if (file.exists(cf)) tryCatch(readRDS(cf), error = function(e) NULL) else NULL
src <- "кэш"
if (is.null(res)) {
  res <- suppressMessages(suppressWarnings(bgmyc.multiphylo(trees, mcmc = a$mcmc,
                                                            burnin = a$burnin, thinning = a$thinning, py1 = 0, py2 = p2, pc1 = 0, pc2 = a$pc2,
                                                            t1 = a$t1, t2 = a$t2, scale = sn$meta$scale, start = a$start, cores = 16L, seed = a$seed)))
  saveRDS(res, cf); src <- "новая" }
m <- summ_pool(res); fmt(m, paste0(tag, " [", src, "]"))

bl <- b$part[names(m$part)]; stopifnot(!anyNA(bl))
va <- vi_ari(m$part, bl); d <- m$pm - b$pm[rownames(m$pm), colnames(m$pm)]
dl <- m$lines - b$lines
mat <- (abs(dl) >= 3) || (va[["VI"]] >= 0.15) || (max(abs(d)) >= 0.05)

vals <- list(py2 = p2, pc2 = a$pc2, source = src, lines = m$lines, base_lines = b$lines,
             dLines = dl, VI = unname(va[["VI"]]), ARI = unname(va[["ARI"]]),
             dPMmax = max(abs(d)), dPMmean = mean(abs(d)), t_mean = m$t_mean,
             base_t_mean = b$t_mean, hpd_lo = m$hpd[1], hpd_hi = m$hpd[2], U = m$U, base_U = b$U,
             evi = m$evi, base_evi = b$evi, r95 = m$r95, base_r95 = b$r95, prob_median = m$prob,
             cand = m$cand, exact = m$exact, k_q025 = m$kq[1], k_q50 = m$kq[2],
             k_q975 = m$kq[3], k_max = m$kmax, w_k_gt100 = m$w_big, material = mat)
bad <- names(vals)[lengths(vals) != 1L]
if (length(bad)) stop("Поля не длины 1: ", paste(bad, collapse = ", "))
D <- as.data.frame(vals, stringsAsFactors = FALSE)

write.csv(D, file.path(BOS,"s22e_tier2_pool_py3.csv"), row.names = FALSE)
say(sprintf("ВЕРДИКТ: dLines %+d | VI %.4f (%.1f%% r95 базы) | dPM %.4f -> %s",
            dl, va[["VI"]], 100*va[["VI"]]/b$r95, max(abs(d)),
            if (mat) "МАТЕРИАЛЬНО" else "не материально"))
say("ГОТОВО: ", format(Sys.time()))