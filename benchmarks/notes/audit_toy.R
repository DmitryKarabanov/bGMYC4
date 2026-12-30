## 2.0b — игрушечные проверки правдоподобия. Пакет НЕ меняется.
REPO <- "C:/GEN/bGMYC4"; setwd(REPO)
suppressPackageStartupMessages(library(bGMYC4)); library(ape)
dir.create("benchmarks/notes", showWarnings = FALSE, recursive = TRUE)
out <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")))

toy1 <- read.tree(text = "((A:1.5,B:1.5):1.5,(C:1,D:1):2);")
toy2 <- read.tree(text = "(((A:1,B:1):1.5,C:2.5):1.5,(D:3,(E:1.2,F:1.2):1.8):1);")
stopifnot(is.ultrametric(toy1), is.ultrametric(toy2), is.binary(toy1), is.binary(toy2))

parts <- function(d, t) { n <- d$n[[t]]; M <- d$list.i.mat[[t]]; S <- d$list.s.nod[[t]]
list(n = n, x = d$internod, A = M[n + 1, ], rows = M[seq_len(n), , drop = FALSE],
     Ey = sum(S[n + 1, ]), Ec = sum(S[seq_len(n), , drop = FALSE])) }
pow <- function(M, p) { P <- M^p; P[M == 0] <- 0; P }
manual <- function(P, py, pc, guard = TRUE) {
  M <- rbind(P$rows, P$A); pv <- c(rep(pc, P$n), py)
  Mp <- if (guard) pow(M, pv) else M^pv
  Ap <- Mp[P$n + 1, ]; Bp <- colSums(Mp[seq_len(P$n), , drop = FALSE])
  Expy <- sum(Ap * P$x); Expc <- sum(Bp * P$x)
  ly <- P$Ey / Expy; lc <- P$Ec / Expc; b <- ly * Ap + lc * Bp
  list(ly = ly, lc = lc, b = b, Ap = Ap, Bp = Bp, Expy = Expy, Expc = Expc,
       logL = sum(log(b) - b * P$x), sumbx = sum(b * P$x)) }
joint <- function(P, py, pc) {
  M <- rbind(P$rows, P$A); Mp <- pow(M, c(rep(pc, P$n), py))
  Ap <- Mp[P$n + 1, ]; Bp <- colSums(Mp[seq_len(P$n), , drop = FALSE]); x <- P$x
  f <- function(z) { l <- exp(z); b <- l[1] * Ap + l[2] * Bp
  if (any(b <= 0)) return(1e12); -sum(log(b) - b * x) }
  o <- optim(c(log(P$Ey / sum(Ap * x)), log(P$Ec / sum(Bp * x))), f,
             method = "Nelder-Mead", control = list(reltol = 1e-14, maxit = 20000))
  list(lam = exp(o$par), logL = -o$value) }

OR <- list(list(tr = toy1, t = 2, A = c(2,1,0), B = c(0,2,4), n = 2, Ey = 1, Ec = 2),
           list(tr = toy1, t = 3, A = c(2,3,2), B = c(0,0,2), n = 1, Ey = 2, Ec = 1),
           list(tr = toy2, t = 3, A = c(2,3,2,1,1), B = c(0,0,2,4,8), n = 2, Ey = 2, Ec = 3))
say("\n── A. Ручной счёт против пакета (допуск 1e-10) ──")
for (k in seq_along(OR)) { o <- OR[[k]]; d <- bgmyc.dataprep(o$tr); P <- parts(d, o$t)
m <- manual(P, 1, 1); pkg <- bgmyc.lik(c(1, 1, o$t), d); j <- joint(P, 1, 1)
ok <- isTRUE(all.equal(as.numeric(P$A), o$A, tolerance = 1e-12)) &&
  isTRUE(all.equal(as.numeric(m$Bp), o$B, tolerance = 1e-12)) &&
  P$n == o$n && P$Ey == o$Ey && P$Ec == o$Ec &&
  abs(m$logL - pkg) < 1e-10 && abs(m$sumbx - d$tree$Nnode) < 1e-10
say("фикстура ", k, " t=", o$t, ": сверка ", if (ok) "OK" else "РАСХОЖДЕНИЕ",
    "; logL пакет ", format(pkg, digits = 10), "; Σb·x ", format(m$sumbx, digits = 10),
    " (Nnode ", d$tree$Nnode, ")")
say("   Moran λ = ", paste(round(c(m$ly, m$lc), 6), collapse = " / "),
    " ; совместный MLE λ = ", paste(round(j$lam, 6), collapse = " / "),
    " ; logL(Moran) ", round(m$logL, 6), " ; logL(MLE) ", round(j$logL, 6)) }

say("\n── B. Переворот аргмакса на toy1 ──")
d1 <- bgmyc.dataprep(toy1)
lm_ <- sapply(2:3, function(t) manual(parts(d1, t), 1, 1)$logL)
lj_ <- sapply(2:3, function(t) joint(parts(d1, t), 1, 1)$logL)
say("Moran: t=2 ", round(lm_[1],6), " t=3 ", round(lm_[2],6), " → argmax t=", which.max(lm_)+1)
say("MLE  : t=2 ", round(lj_[1],6), " t=3 ", round(lj_[2],6), " → argmax t=", which.max(lj_)+1)

say("\n── C. Защита 0^0 (toy2, t=3, py=pc=0) ──")
d2 <- bgmyc.dataprep(toy2); P2 <- parts(d2, 3)
g <- manual(P2, 0, 0, TRUE); ng <- manual(P2, 0, 0, FALSE)
say("с защитой: λ_c ", round(g$lc,6), " logL ", round(g$logL,6),
    " ; пакет ", round(bgmyc.lik(c(0,0,3), d2), 6))
say("без защиты: λ_c ", round(ng$lc,6), " logL ", round(ng$logL,6),
    " ; ΔlogL ", round(ng$logL - g$logL, 6), " ; λ_c ratio ", round(g$lc/ng$lc, 6))
fake <- list(par = matrix(c(0,0,3,NA), nrow = 1,
                          dimnames = list(NULL, c("py","pc","t","logpost"))), tree = toy2)
class(fake) <- "singlebgmyc"
cr <- checkrates(fake)
say("checkrates λ_c ", round(cr[1,"lambda.coal"],6), " (ожидаю 0.375 — защиты нет)")

writeLines(out, "benchmarks/notes/audit_toy.txt", useBytes = TRUE)
say("\nЛог: benchmarks/notes/audit_toy.txt")