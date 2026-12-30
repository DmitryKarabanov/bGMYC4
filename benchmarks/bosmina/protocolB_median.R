## ══ 1.1c · Протокол B: VI-медиана на пуле Bosmina (B2-800-hap), без MCMC ══
## B1/B2 — невидимость и инварианты; B4 — свип порога (плато нет);
## B6 — аудит против point@0.05; B7/B8 — материал и наглядность (локально).
## B3 (R̂/ESS) отложена до 2.1 по зависимостям ROADMAP; B5 необязательный, не выполнен.
REPO <- "C:/GEN/bGMYC4"
BL <- file.path(REPO, "benchmarks", "baseline")
BM <- file.path(REPO, "benchmarks", "bosmina")
suppressPackageStartupMessages({library(bGMYC4); library(ape); library(parallel)})
if (!exists("bgmyc.median", mode = "function")) stop("Установи ветку fast-lik")
out <- character(0); say <- function(...) { z <- paste0(...); cat(z, "\n"); out <<- c(out, z) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")),
    "; ape ", as.character(packageVersion("ape")))

## --- реконструкция res из замороженного слепка (как в 1.0.1) ---
snap  <- readRDS(file.path(BL, "B2_800_hap.rds"))
trees <- readRDS(file.path(BM, "trees_collapsed_800.rds"))
stopifnot(length(snap$par) == length(trees))
cl <- parallel::makeCluster(16)
parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
parallel::clusterExport(cl, "trees", envir = environment())
mr <- parallel::parLapply(cl, trees, function(tr) bgmyc.dataprep(tr)$mrca.nodes)
parallel::stopCluster(cl)
res <- structure(lapply(seq_along(trees), function(q)
  structure(list(par = snap$par[[q]], tree = trees[[q]], mrca = mr[[q]]),
            class = "singlebgmyc")), class = "multibgmyc")

## --- B1/B2 ---
pm <- snap$probmat
d_pm <- max(abs(unclass(spec.probmat(res)) - unclass(pm)))
t_part <- system.time(p <- bgmyc.partitions(res))[["elapsed"]]
d_rec <- max(abs(bGMYC4:::.partitions_probmat(p) - unclass(pm)))
say("B1/B2: max|d| probmat=", format(d_pm, digits = 3),
    "; реконструкции=", format(d_rec, digits = 3),
    "; сумма весов=", format(sum(p$weights), digits = 12), "; U=", p$n_unique)
stopifnot(d_pm <= 1e-10, d_rec <= 1e-10, abs(sum(p$weights) - 1) < 1e-10)

## --- пред-замер стоимости top-K ---
w <- p$weights; U <- p$n_unique
cw <- cumsum(w[order(w, decreasing = TRUE)])
Kcover <- which(cw >= 0.99)[1L]
Kused  <- min(Kcover, 1000L, U)
per <- system.time(replicate(300, bGMYC4:::.vi(p$partitions[1, ], p$partitions[2, ])))[["elapsed"]] / 300
say("Пред-замер: K покрытия 0.99 = ", Kcover, "; будет K = ", Kused,
    "; парных VI ~ ", format(Kused * U, scientific = TRUE),
    "; ", round(per * 1e6, 1), " мкс/VI → оценка ", round(Kused * U * per / 60, 1), " мин")

## --- VI-медиана на пуле ---
t_med <- system.time(m <- bgmyc.median(p))[["elapsed"]]
say("medoid: кластеров ", m$n_clusters, "; вес ", format(m$probability, digits = 4),
    "; ожидаемое VI ", round(m$expected_vi, 4), " нат; кандидатов ", m$candidates,
    "; exact ", m$exact, "; время ", round(t_med / 60, 1), " мин")

## --- устойчивость топ-K (гейт S1 покрыл только точный medoid) ---
t200 <- system.time(m2 <- bgmyc.median(p, top = 200L))[["elapsed"]]
same <- identical(unname(m$partition), unname(m2$partition))
say("Устойчивость: top=200 → кластеров ", m2$n_clusters, "; то же разбиение ", same,
    "; VI(auto, 200) = ", round(bGMYC4:::.vi(m$partition, m2$partition), 4),
    "; время ", round(t200 / 60, 1), " мин")

## --- B4: свип порога (на Bosmina плато нет) ---
cl_point <- function(pe, sq) { v <- integer(length(sq)); names(v) <- sq
for (i in seq_along(pe)) v[pe[[i]]] <- i; stopifnot(all(v > 0L)); v }
sw <- c(0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 0.9)
ncl <- vapply(sw, function(cc) length(suppressWarnings(bgmyc.point(pm, cc))), integer(1))
say("B4 свип cutoff: ", paste(paste0(sw, "→", ncl), collapse = "  "))
say("   VI-медиана даёт одно число без выбора cutoff: ", m$n_clusters)

## --- B6: аудит против point@0.05 ---
pt  <- cl_point(suppressWarnings(bgmyc.point(pm, 0.05)), rownames(pm))
med <- m$partition[names(pt)]
ari <- aricode::ARI(as.integer(pt), as.integer(med))
vi_raw <- bGMYC4:::.vi(pt, med)
vi_ref <- aricode::compare_clustering(as.integer(pt), as.integer(med))$VI
tb <- table(pt, med)
changed <- vapply(seq_along(pt), function(i)
  !setequal(which(pt == pt[i]), which(med == med[i])), logical(1))
merges <- sum(apply(tb, 2L, function(col) sum(col > 0) > 1L))
splits <- sum(apply(tb, 1L, function(row) sum(row > 0) > 1L))
thr_mean <- mean(unlist(lapply(snap$par, function(x) x[, 3]), use.names = FALSE))
say("B6: кластеров point ", length(unique(pt)), " / VI-медиана ", m$n_clusters,
    "; средний порог апостериора ", round(thr_mean, 2))
say("   ARI=", round(ari, 4), "; сырая VI=", round(vi_raw, 4),
    " нат (aricode ", round(vi_ref, 4), "; |d|=", format(abs(vi_raw - vi_ref), digits = 3), ")")
say("   доля типсов, сменивших состав соседей: ", round(100 * mean(changed), 1), " %",
    "; слияний (медиана крупнее) ", merges, "; разделений (медиана мельче) ", splits)
stopifnot(abs(vi_raw - vi_ref) <= 1e-10)

## --- B7/B8: материалы ЛОКАЛЬНО (метки не публикуются) ---
write.csv(data.frame(tip = names(pt), point = as.integer(pt), median = as.integer(med)),
          file.path(BM, "local_median_vs_point.csv"), row.names = FALSE)
tr <- trees[[1]]
pdf(file.path(BM, "local_median_tree.pdf"), width = 16, height = 12)
par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
ape::plot.phylo(tr, tip.color = rainbow(max(pt))[pt[tr$tip.label]], cex = 0.4,
                main = paste0("point@0.05: ", length(unique(pt)), " clusters"))
ape::plot.phylo(tr, tip.color = rainbow(max(med))[med[tr$tip.label]], cex = 0.4,
                main = paste0("VI-median: ", m$n_clusters, " clusters"))
dev.off()
gi <- readLines(file.path(REPO, ".gitignore"), warn = FALSE)
if (!any(gi == "benchmarks/bosmina/local_*"))
  writeLines(c(gi, "benchmarks/bosmina/local_*"), file.path(REPO, ".gitignore"))

## --- числа для коммита ---
tab <- data.frame(config = "B2_800_hap", n_tips = length(p$tips), n_trees = length(trees),
                  n_samples = p$n_samples, U = U, K_cover = Kcover, K_used = m$candidates,
                  exact = m$exact, time_partitions_s = round(t_part, 2),
                  time_median_s = round(t_med, 1), time_top200_s = round(t200, 1),
                  nclust_point = length(unique(pt)), nclust_median = m$n_clusters,
                  mean_threshold = thr_mean, ARI = ari, VI_raw = vi_raw, VI_aricode = vi_ref,
                  share_changed = mean(changed), merges = merges, splits = splits,
                  same_top200 = same, probmat_diff = d_pm, recon_diff = d_rec,
                  weights_sum = sum(p$weights))
write.csv(tab, file.path(BM, "protocolB_median.csv"), row.names = FALSE)
say("B3 (R̂/ESS) — отложена до 2.1; B5 (внешний сигнал) — необязательный, не выполнен.")
say("B7: вердикт автора вписать после просмотра local_median_vs_point.csv / local_median_tree.pdf")
writeLines(out, file.path(BM, "step12.txt"), useBytes = TRUE)
say("Готово. Лог: benchmarks/bosmina/step12.txt; числа: protocolB_median.csv")