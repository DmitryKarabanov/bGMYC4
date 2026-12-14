# 2.0b: инвариант экспозиции профильного правдоподобия и защита 0^0.
# Основание: benchmarks/notes/likelihood_audit.md, раздел II.

.inv_parts <- function(d, t) {
  list(n = d$n[[t]], M = d$list.i.mat[[t]], S = d$list.s.nod[[t]], x = d$internod)
}
.inv_profile <- function(P, py, pc, guard = TRUE) {
  pv <- c(rep(pc, P$n), py)
  Mp <- P$M^pv
  if (guard) Mp[P$M == 0] <- 0
  Ap <- Mp[P$n + 1, ]
  Bp <- colSums(Mp[seq_len(P$n), , drop = FALSE])
  Ey <- sum(P$S[P$n + 1, ])
  Ec <- sum(P$S[seq_len(P$n), , drop = FALSE])
  ly <- Ey / sum(Ap * P$x)
  lc <- Ec / sum(Bp * P$x)
  b  <- ly * Ap + lc * Bp
  list(Ey = Ey, Ec = Ec, ly = ly, lc = lc,
       logL = sum(log(b) - b * P$x), sumbx = sum(b * P$x))
}
.inv_toy2 <- "(((A:1,B:1):1.5,C:2.5):1.5,(D:3,(E:1.2,F:1.2):1.8):1);"

test_that("profile exposure invariant: sum(b*x) == Nnode, events partition Nnode", {
  trees <- list(
    toy1  = ape::read.tree(text = "((A:1.5,B:1.5):1.5,(C:1,D:1):2);"),
    toy2  = ape::read.tree(text = .inv_toy2)
  )
  set.seed(20261209)
  trees$rcoal12 <- ape::rcoal(12)
  data(east10, package = "bGMYC4", envir = environment())
  trees$east1 <- east10[[1]]
  
  grid <- rbind(c(1, 1), c(0, 0), c(0.5, 1.7), c(1.5, 0.2))
  
  for (nm in names(trees)) {
    tr <- trees[[nm]]
    d  <- bgmyc.dataprep(tr)
    NN <- tr$Nnode
    ths <- if (NN > 40) unique(as.integer(round(seq(2, NN, length.out = 25)))) else 2:NN
    for (t in ths) {
      P <- .inv_parts(d, t)
      if (P$n < 1) next
      for (k in seq_len(nrow(grid))) {
        py <- grid[k, 1]; pc <- grid[k, 2]
        r  <- .inv_profile(P, py, pc)
        lbl <- paste(nm, "t=", t, "py=", py, "pc=", pc)
        expect_equal(as.numeric(r$Ey + r$Ec), as.numeric(NN), info = lbl)
        expect_lt(abs(r$sumbx - NN), 1e-10)
      }
    }
  }
})

test_that("bgmyc.lik guards 0^0 at p = 0 (empty intervals contribute zero rate)", {
  d <- bgmyc.dataprep(ape::read.tree(text = .inv_toy2))
  P <- .inv_parts(d, 3)
  g  <- .inv_profile(P, 0, 0, guard = TRUE)
  ng <- .inv_profile(P, 0, 0, guard = FALSE)
  expect_equal(bgmyc.lik(c(0, 0, 3), d), g$logL, tolerance = 1e-12)
  expect_equal(g$lc,  3 / 3.7, tolerance = 1e-12)   # 0.810811 — с защитой
  expect_equal(ng$lc, 0.375,   tolerance = 1e-12)   # без защиты
  expect_gt(abs(ng$logL - g$logL), 0.7)             # измерено 0.727005
})

test_that("bgmyc.lik_fast matches bgmyc.lik at p = 0 (guard on the fast path)", {
  d <- bgmyc.dataprep(ape::read.tree(text = .inv_toy2))
  d$.fastcache <- new.env(parent = emptyenv())
  for (par in list(c(0, 0, 3), c(1, 1, 3), c(0.5, 1.7, 3), c(0, 0, 2))) {
    expect_equal(bgmyc.lik_fast(par, d), bgmyc.lik(par, d), tolerance = 1e-8)
  }
})
