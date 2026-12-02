## ══ 0.3 · Шаг 3.2. Декомпозиция правдоподобия + H6 + вердикт 0^0 ══
REPO <- "C:/GEN/bGMYC4"; PD <- file.path(REPO,"benchmarks","profiling")
DIRB <- file.path(REPO,"benchmarks","bosmina"); BD <- file.path(REPO,"benchmarks","baseline")
suppressPackageStartupMessages(library(bGMYC4))
out <- character(0); say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s) }

g <- read.csv(file.path(PD,"timings_03.csv"))
say("── Стоимость вызова lik по порогам (мс), из шага 3.1 ──")
print(g[!is.na(g$frac), c("tree","tips","threshold","n_species","nrow","density","t_lik_ms")],
      row.names = FALSE, digits = 4)

s <- readRDS(file.path(BD,"B2_MCC_601.rds"))
say("0^0: min(py)=", format(min(s$par[,1]), digits=6), "; min(pc)=", format(min(s$par[,2]), digits=6),
    "  (>0 => защита no-op)")

say("H6: до cmpfun ", typeof(body(bGMYC4::bgmyc.lik)))
lik_c <- compiler::cmpfun(bGMYC4::bgmyc.lik)
say("H6: после cmpfun ", typeof(body(lik_c)))

timeit <- function(f, target = 0.3) {
  pilot <- system.time(for (i in 1:20) f())[["elapsed"]]/20
  N <- max(50L, min(500000L, as.integer(target/max(pilot,1e-8))))
  1000*system.time(for (i in 1:N) f())[["elapsed"]]/N
}

Trees <- list(bosmina220 = readRDS(file.path(DIRB,"mcc_collapsed.rds")),
              bosmina601 = readRDS(file.path(DIRB,"mcc_full.rds")))
rows <- list(); k <- 0
for (nm in names(Trees)) {
  tr <- Trees[[nm]]; dat <- bGMYC4::bgmyc.dataprep(tr); NN <- tr$Nnode
  for (ti0 in c(20L, 40L, as.integer(round(0.5*NN)), as.integer(round(0.9*NN)))) {
    ti <- max(2L, min(NN, ti0)); n <- dat$n[[ti]]
    if (n < 1L) { say("пропуск порога ", ti, " (n=0)"); next }
    mat <- dat$list.i.mat[[ti]]; sn <- dat$list.s.nod[[ti]]; x <- dat$internod
    py <- 0.3; pc <- 1.0; p <- c(rep(pc, n), py)
    mat_p <- mat^p; mat_p[mat == 0] <- 0
    dc <- sum(mat_p[1:n,,drop=FALSE] %*% x); dy <- sum(mat_p[n+1,] %*% x)
    lc <- sum(sn[1:n,,drop=FALSE])/dc; ly <- sum(sn[n+1,])/dy
    lam <- c(rep(lc,n), ly); b <- as.numeric(t(mat_p) %*% lam)
    
    t_pow  <- timeit(function() mat^p)
    t_pg   <- timeit(function() { z <- mat^p; z[mat == 0] <- 0; z })
    t_den  <- timeit(function() c(sum(mat_p[1:n,,drop=FALSE] %*% x), sum(mat_p[n+1,] %*% x)))
    t_num  <- timeit(function() c(sum(sn[1:n,,drop=FALSE]), sum(sn[n+1,])))
    t_b    <- timeit(function() as.numeric(t(mat_p) %*% lam))
    t_fin  <- timeit(function() sum(log(b) - b*x))
    t_full <- timeit(function() bGMYC4::bgmyc.lik(c(py,pc,ti), dat))
    t_cmp  <- timeit(function() lik_c(c(py,pc,ti), dat))
    t_row  <- timeit(function() mat[n+1,]^py)
    t_blk  <- timeit(function() mat[1:n,,drop=FALSE]^pc)
    guard  <- max(0, t_pg - t_pow); parts <- t_pow + guard + t_den + t_num + t_b + t_fin
    k <- k + 1
    rows[[k]] <- data.frame(tree=nm, threshold=ti, n_species=n, nrow=nrow(mat),
                            density=mean(mat!=0), pow=t_pow, guard=guard, denom=t_den, numer=t_num, b=t_b,
                            final=t_fin, parts=parts, full=t_full, cmpfun=t_cmp, pow_yule_row=t_row, pow_coal_block=t_blk)
    say("── ", nm, " порог ", ti, ": n=", n, " строк=", nrow(mat), " плотность=", round(mean(mat!=0),3))
    say("   pow ", round(t_pow,3), " | guard ", round(guard,3), " | denom ", round(t_den,3),
        " | numer ", round(t_num,3), " | b(t+%*%) ", round(t_b,3), " | final ", round(t_fin,3),
        " | сумма частей ", round(parts,3), " | lik целиком ", round(t_full,3),
        " | cmpfun ", round(t_cmp,3), " мс")
    say("   H4: степень строки Юла ", round(t_row,4), " мс; коал. блока ", round(t_blk,3), " мс")
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(PD,"decomp_03.csv"), row.names=FALSE)
writeLines(out, file.path(PD,"step03b.txt"), useBytes=TRUE)
say("Сохранено: decomp_03.csv, step03b.txt")