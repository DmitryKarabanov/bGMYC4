## ══ 1.0.1 · Шаг 2 (ред. 2). Апостериор разбиений на замороженных слепках ══
## Две схемы слепков:
##   par — список матриц по деревьям  → пул multibgmyc (B1, B2_800_hap)
##   par — одна матрица (цепи слиты)  → одиночный singlebgmyc (B2_MCC_*)
REPO <- "C:/GEN/bGMYC4"
BL <- file.path(REPO, "benchmarks", "baseline")
BM <- file.path(REPO, "benchmarks", "bosmina")
devtools::load_all(REPO)
suppressPackageStartupMessages({library(ape); library(parallel)})
out <- character(0)
say <- function(...) { z <- paste0(...); cat(z, "\n"); out <<- c(out, z) }

mk_res <- function(tree, par, mrca)
  structure(list(par = par, tree = tree, mrca = mrca), class = "singlebgmyc")

get_mrca <- function(trees, cores = 16L) {
  nt <- length(trees)
  if (nt >= 8L) {
    cl <- parallel::makeCluster(min(cores, nt))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
    parallel::clusterExport(cl, "trees", envir = environment())
    parallel::parLapply(cl, trees, function(tr) bgmyc.dataprep(tr)$mrca.nodes)
  } else {
    lapply(trees, function(tr) bgmyc.dataprep(tr)$mrca.nodes)
  }
}

check_config <- function(name, trees, snapfile, cores = 16L) {
  snap <- readRDS(snapfile)
  pooled_par <- is.matrix(snap$par)
  if (pooled_par) {
    stopifnot(length(trees) == 1L, ncol(snap$par) == 4L)
    nt <- 1L
    mr <- bgmyc.dataprep(trees[[1]])$mrca.nodes
    res <- mk_res(trees[[1]], snap$par, mr)
    thr_all <- snap$par[, 3]
    schema <- "pooled_single"
  } else {
    nt <- length(trees)
    stopifnot(is.list(snap$par), length(snap$par) == nt,
              is.matrix(snap$par[[1]]), ncol(snap$par[[1]]) == 4L)
    mr <- get_mrca(trees, cores)
    res <- structure(lapply(seq_len(nt), function(q)
      mk_res(trees[[q]], snap$par[[q]], mr[[q]])), class = "multibgmyc")
    thr_all <- unlist(lapply(snap$par, function(m) m[, 3]), use.names = FALSE)
    schema <- "multi_pool"
  }
  say("── ", name, " [", schema, "]: деревьев ", nt, ", типсов ", length(trees[[1]]$tip.label))
  
  ## B1: численная невидимость — постобработка на замороженных выборках
  pm_f <- snap$probmat
  pm_n <- spec.probmat(res)
  d_pm  <- max(abs(unclass(pm_n) - unclass(pm_f)))
  id_pm <- identical(unclass(pm_n), unclass(pm_f))
  sp_n  <- bgmyc.spec(res)$specprobs
  id_sp <- identical(sp_n, snap$specprobs)
  
  ## Новый слой: апостериор разбиений
  t_part <- system.time(p <- bgmyc.partitions(res))[["elapsed"]]
  t_rec  <- system.time(P2 <- bGMYC4:::.partitions_probmat(p))[["elapsed"]]
  d_rec  <- max(abs(P2 - unclass(pm_f)))
  k <- apply(p$partitions, 1L, max)
  mcw <- sum(k * p$weights)
  ok <- abs(sum(p$weights) - 1) < 1e-10 && d_rec <= 1e-10 && d_pm <= 1e-10 &&
    abs(mcw - mean(thr_all)) < 1e-8
  say("   выборки ", p$n_samples, "; уникальных разбиений ", p$n_unique,
      "; время partitions ", round(t_part, 3), " с; реконструкция ", round(t_rec, 3), " с")
  say("   max|d| probmat=", format(d_pm, digits = 3), " (identical ", id_pm,
      "); specprobs identical ", id_sp, "; max|d| реконструкции=", format(d_rec, digits = 3))
  say("   сумма весов ", format(sum(p$weights), digits = 12),
      "; среднее кластеров ", round(mcw, 4), " vs средний порог ", round(mean(thr_all), 4),
      "; ГЕЙТ ", if (ok) "ПРОЙДЕН" else "ПРОВАЛ")
  data.frame(config = name, par_schema = schema, n_tips = length(p$tips), n_trees = nt,
             n_samples = p$n_samples, n_unique = p$n_unique,
             time_partitions_s = round(t_part, 3), time_reconstruct_s = round(t_rec, 3),
             max_diff_probmat = d_pm, probmat_identical = id_pm,
             specprobs_identical = id_sp, max_diff_reconstruction = d_rec,
             weights_sum = sum(p$weights), mean_clusters_weighted = mcw,
             mean_threshold = mean(thr_all), gate_ok = ok)
}

rows <- list()
save_rows <- function() write.csv(do.call(rbind, rows),
                                  file.path(BM, "partitions_check.csv"), row.names = FALSE)

data(east10)
rows[[1]] <- check_config("B1_east10", east10, file.path(BL, "B1_east10.rds")); save_rows()

m601 <- readRDS(file.path(BM, "mcc_full.rds"))
rows[[2]] <- check_config("B2_MCC_601", list(m601), file.path(BL, "B2_MCC_601.rds")); save_rows()

m220 <- readRDS(file.path(BM, "mcc_collapsed.rds"))
rows[[3]] <- check_config("B2_MCC_220", list(m220), file.path(BL, "B2_MCC_220.rds")); save_rows()

t800 <- readRDS(file.path(BM, "trees_collapsed_800.rds"))
rows[[4]] <- check_config("B2_800_hap", t800, file.path(BL, "B2_800_hap.rds")); save_rows()

writeLines(out, file.path(BM, "step10.txt"), useBytes = TRUE)
say("Готово. Лог: benchmarks/bosmina/step10.txt; таблица: partitions_check.csv")