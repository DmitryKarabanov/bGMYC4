SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
rate_gap <- function(par, data) {
  g <- vapply(seq_len(nrow(par)), function(i) {
    ti <- as.integer(par[i, 3])
    if (ti < 2 || ti > length(data$n)) return(NA_real_)
    n <- data$n[[ti]]; if (n == 0) return(NA_real_)
    mat <- data$list.i.mat[[ti]]; sv <- data$list.s.nod[[ti]]; x <- data$internod
    p <- c(rep(par[i, 2], n), par[i, 1]); mp <- mat^p; mp[mat == 0] <- 0
    Dy <- sum(mp[n + 1, ] * x); Ey <- sum(sv[n + 1, ])
    if (Dy <= 0 || Ey <= 0) return(NA_real_)
    Dc <- as.numeric(mp[seq_len(n), , drop = FALSE] %*% x)
    Ec <- as.numeric(rowSums(sv[seq_len(n), , drop = FALSE]))
    if (any(Dc <= 0) || sum(Dc) <= 0) return(NA_real_)
    (sum(Ec) / sum(Dc)) / (Ey / Dy)
  }, numeric(1))
  stats::median(g, na.rm = TRUE)
}
fx <- readRDS(file.path(SD, "s4", "fixtures.rds"))
z <- fx[["s4_S60_r13__A_clade_20"]]; tr <- z$tree
tc <- read.csv(file.path(SD, "tune_s1a.csv"))
sc <- as.numeric(tc[tc$S == z$S, c("scale1", "scale2", "scale3")])
set.seed(2401)
res <- bgmyc.singlephy(tr, mcmc = 20000, burnin = 2000, thinning = 20,
                       py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                       scale = sc, start = c(1, 1, round(tr$Nnode * 0.10)))
dp <- bGMYC4::bgmyc.dataprep(tr)
cr <- bGMYC4::checkrates(res)
cat("класс:", class(cr), "| dim:", dim(cr), "\n")
cat("колонки:", paste(colnames(cr), collapse = " | "), "\n")
print(head(cr, 3))
cat("\nмедианы колонок:\n"); print(apply(cr, 2, median, na.rm = TRUE))
mine <- rate_gap(res[["par"]], dp)
cat("\nмоё median(lambda_c/lambda_y):", round(mine, 6), "\n")
cn <- colnames(cr)
if (all(c("lambda.div", "lambda.coal") %in% cn))
  cat("checkrates median(lambda.coal/lambda.div):",
      round(median(cr[, "lambda.coal"] / cr[, "lambda.div"], na.rm = TRUE), 6), "\n")
for (nm in cn[grepl("rat|gap|ratio", cn, ignore.case = TRUE)])
  cat("checkrates колонка", nm, "медиана:", round(median(cr[, nm], na.rm = TRUE), 6), "\n")
