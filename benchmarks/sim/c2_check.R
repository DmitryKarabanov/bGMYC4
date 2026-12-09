REPO <- "C:/GEN/bGMYC4"; setwd(REPO)
suppressPackageStartupMessages(library(bGMYC4)); library(ape)
source("benchmarks/sim/c2_likelihoods.R", encoding = "UTF-8")
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }

toy1 <- read.tree(text="((A:1.5,B:1.5):1.5,(C:1,D:1):2);")
toy2 <- read.tree(text="(((A:1,B:1):1.5,C:2.5):1.5,(D:3,(E:1.2,F:1.2):1.8):1);")
EXP <- list(list(tr=toy1,t=2,v1=-3.0073741,v3=-4.0059029,v4=-2.3921973),
            list(tr=toy1,t=3,v1=-3.0859774,v3=-3.5655505,v4=NA),
            list(tr=toy2,t=3,v1=-4.5766601,v3=-6.6246442,v4=-5.6136282))
say("── A. V1 против пакета; V3/V4 против ручного счёта ──")
for (e in EXP) {
  d <- c2_attach(bgmyc.dataprep(e$tr)); p <- c(1,1,e$t)
  v1 <- c2_v1(p,d); pk <- bgmyc.lik(p,d); v3 <- c2_v3(p,d); v4 <- c2_v4(p,d)
  ok <- abs(v1-pk) < 1e-10 && abs(v1-e$v1) < 1e-6 && abs(v3-e$v3) < 1e-6 &&
    (is.na(e$v4) || abs(v4-e$v4) < 1e-6)
  say("t=",e$t,": ",if(ok) "OK" else "РАСХОЖДЕНИЕ",
      "; V1 ",round(v1,7)," (пакет ",round(pk,7),"); V3 ",round(v3,7),"; V4 ",round(v4,7))
}
say("\n── B. Свойства на всех порогах (py=pc=1 и py=pc=0) ──")
for (tr in list(toy1,toy2)) {
  d <- c2_attach(bgmyc.dataprep(tr))
  for (pp in list(c(1,1),c(0,0),c(0.5,1.7))) {
    gaps <- numeric(0); propri <- TRUE
    for (t in 2:tr$Nnode) {
      p <- c(pp,t); m <- .c2_meta(d,t,d$.c2cache)
      gaps <- c(gaps, c2_v1(p,d) - c2_v3(p,d))
      propri <- propri && m$Ey >= 1 && m$Ec >= 1
    }
    say("Nnode ",tr$Nnode," py=",pp[1]," pc=",pp[2],
        ": разрыв V1-V3 min ",round(min(gaps),6)," (должен быть >= 0)",
        "; E_y,E_c >= 1 везде: ",propri)
  }
}
say("\n── C. Замкнутая форма V4 против численного интегрирования ──")
for (z in list(c(1,3.5),c(2,5),c(2,7.3),c(3,11.4))) {
  E <- z[1]; Ex <- z[2]
  num <- integrate(function(l) l^(E-1)*exp(-l*Ex), 0, Inf)$value
  ana <- exp(lgamma(E) - E*log(Ex))
  say("E=",E," Exp=",Ex,": числ ",format(num,digits=10),
      "; аналит ",format(ana,digits=10),"; отн.разница ",format(abs(num-ana)/ana,digits=3))
}
writeLines(out,"benchmarks/notes/c2_check.txt",useBytes=TRUE)

say("\n── D. Точное тождество V4 - V3 = g(E_y) + g(E_c) ──")
gE <- function(E) lgamma(E) - E*log(E) + E
for (tr in list(toy1, toy2)) {
  d <- c2_attach(bgmyc.dataprep(tr)); worst <- 0
  for (pp in list(c(1,1), c(0,0), c(0.5,1.7), c(1.5,0.2))) {
    for (t in 2:tr$Nnode) {
      p <- c(pp, t); m <- .c2_meta(d, t, d$.c2cache)
      worst <- max(worst, abs((c2_v4(p,d) - c2_v3(p,d)) - (gE(m$Ey) + gE(m$Ec))))
    }
  }
  say("Nnode ", tr$Nnode, ": max|V4-V3 - (g(E_y)+g(E_c))| = ", format(worst, digits=3))
}
