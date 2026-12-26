## К0 шаг 1: тайминги dataprep/gibbs на m21e S40_r2, lik против lik_fast
## Пакет не меняется; артефакт — local_perf_k0_s40r2.rds (benchmarks/sim)
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

FID <- "S40_r2"
f_ch <- file.path(SD, "m21e", paste0("chains_", FID, ".rds"))
f_tc <- file.path(SD, "tune_s1a.csv")
if (!file.exists(f_ch)) stop("Нет фикстуры: ", f_ch)
if (!file.exists(f_tc)) stop("Нет тюнинга: ", f_tc)

tr <- get_tree(unwrap_chains(readRDS(f_ch)))
tc <- read.csv(f_tc)
sc <- as.numeric(unlist(tc[tc[["S"]] == 40, c("scale1", "scale2", "scale3")],
                        use.names = FALSE))
stopifnot(length(sc) == 3L, all(sc > 0))
NN <- tr$Nnode; t0 <- round(NN * 0.35)
cat("Фикстура:", FID, "| типсов:", length(tr$tip.label), "| Nnode:", NN, "| t0:", t0, "\n")

t_dp <- system.time(dat <- bgmyc.dataprep(tr))[["elapsed"]]
cat("dataprep:", round(t_dp, 3), "s | object.size:",
    format(object.size(dat), units = "MB"), "\n")

run <- function(lik) {
  set.seed(42)
  suppressMessages(bgmyc.gibbs(dat, m = 50000, burnin = 5000, thinning = 50,
                               py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NN,
                               scale = sc, start = c(1, 1, t0), likelihood = lik, prior = bgmyc.prior))
}
t_slow <- system.time(a <- run(bgmyc.lik))[["elapsed"]]
t_fast <- system.time(b <- run(bgmyc.lik_fast))[["elapsed"]]

same_par <- identical(a$par[, 1:3], b$par[, 1:3])
same_acc <- identical(a$accept, b$accept)
d_lp <- max(abs(a$par[, 4] - b$par[, 4]))
cat("gibbs 50k lik:", round(t_slow, 2), "s | lik_fast:", round(t_fast, 2),
    "s | ускорение:", round(t_slow / t_fast, 1), "x\n")
cat("par[,1:3] identical:", same_par, "| accept identical:", same_acc,
    "| max |dlogpost|:", format(d_lp, digits = 3), "\n")

sha <- tryCatch(system2("git", c("-C", "C:/GEN/bGMYC4", "rev-parse", "--short", "HEAD"),
                        stdout = TRUE), error = function(e) NA_character_)
out <- list(fid = FID, n_tips = length(tr$tip.label), Nnode = NN, scale = sc,
            seed = 42, mcmc = 50000, burnin = 5000, thinning = 50,
            t_dataprep = t_dp, size_dat = object.size(dat),
            t_lik = t_slow, t_fast = t_fast, speedup = t_slow / t_fast,
            same_par = same_par, same_acc = same_acc, max_dlogpost = d_lp,
            meta = list(package_version = as.character(packageVersion("bGMYC4")),
                        commit = sha, R = R.version.string, time = Sys.time()))
saveRDS(out, file.path(SD, "local_perf_k0_s40r2.rds"))
cat("Сохранено:", file.path(SD, "local_perf_k0_s40r2.rds"), "\n")
