setwd("C:/GEN/bGMYC4"); suppressPackageStartupMessages(library(bGMYC4)); library(ape)
source("benchmarks/sim/c2_likelihoods.R", encoding = "UTF-8")
toy1 <- read.tree(text="((A:1.5,B:1.5):1.5,(C:1,D:1):2);")
d <- c2_attach(bgmyc.dataprep(toy1))
for (t in c(2,3)) {
  m <- .c2_meta(d, t, d$.c2cache); w <- .c2_pow(d, t, m, 1, 1)
  cat("t=", t, "; A=", w$Ap, "; синглтонов=", t - m$n, "\n")
  for (lc in c(1e-1, 1e-3, 1e-6, 1e-9, 1e-12)) {
    o <- optimize(function(ly) -c2_v2(c(1,1,t,ly,lc), d), c(1e-6, 10))
    cat("   lambda_c=", lc, " lambda_y*=", round(o$minimum,6),
        " logL=", round(-o$objective,6), "\n")
  }
}
