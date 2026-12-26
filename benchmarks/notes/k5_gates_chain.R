## ══ К5 · Шаг 3b: гейт G4 — цепи 20k, κ∈{0,1,∞}, F1+F2, seed 42. Без таймингов.
## ══ A = замороженный оракул lik_ps; B = ps_lik(kappa) из ps_lib.R.
## ══ Критерий объявлен до прогона: par[,1:3] и accept — identical(); logpost max|Δ| ≤ 1e-8.
REPO <- "C:/GEN/bGMYC4"
SD <- file.path(REPO,"benchmarks","sim"); BN <- file.path(REPO,"benchmarks","notes")
BD <- file.path(REPO,"benchmarks","baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
source(file.path(SD,"ps_lib.R"))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); LOG$lines <- c(LOG$lines, s) }

fA <- file.path(SD,"local_k5_A_lik_ps.rds")
if (file.exists(fA)) A <- readRDS(fA) else {
  A <- new.env(parent = baseenv()); fnd <- character(0)
  for (e in parse(file = file.path(SD,"2.4.e1.R")))
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% c("rates_ps","lik_ps")) {
      eval(e, envir = A); fnd <- c(fnd, as.character(e[[2L]]))
    }
  stopifnot(length(fnd) == 2L)
}
stopifnot(is.function(A$lik_ps), is.function(ps_lik))
FX <- new.env(parent = globalenv()); source(file.path(SD,"fixture_lib.R"), local = FX)
data(east10, package = "bGMYC4", envir = environment())
tr1 <- FX$get_tree(FX$unwrap_chains(readRDS(file.path(SD,"m21e","chains_S40_r2.rds"))))
tr2 <- east10[[1]]
say("К5 гейт G4 | ", format(Sys.time()), " | mcmc 20000 / burnin 2000 / thinning 20 / seed 42")

tc <- read.csv(file.path(SD,"tune_s1a.csv"))
sc1 <- as.numeric(tc[tc$S == 40, c("scale1","scale2","scale3")])
stopifnot(length(sc1) == 3L, all(sc1 > 0))
sc2 <- c(3.410213417155656, 4.273916906120883, 10.818436474120736)   # паспорт 0.2, B1
tb1 <- file.path(BD,"tune_B1.txt")
if (file.exists(tb1)) {
  tl <- readLines(tb1, warn = FALSE)
  say("tune_B1.txt: ", paste(tl, collapse = " | "))
  nums <- as.numeric(unlist(regmatches(tl, gregexpr("[0-9]+\\.[0-9]{6,}", tl))))
  if (length(nums) >= 3L) {
    ok <- isTRUE(all.equal(nums[1:3], sc2, tolerance = 1e-12))
    say("scale B1 файл против паспорта: ", ok)
    if (ok) sc2 <- nums[1:3]
  } else say("scale B1: трёх длинных чисел в файле нет — беру паспортное")
} else say("tune_B1.txt нет — беру паспортное scale B1")
say("scale F1 ", paste(sprintf("%.12g", sc1), collapse=" / "),
    " | scale F2 ", paste(sprintf("%.12g", sc2), collapse=" / "))

fixtures <- list(F1_S40_r2 = list(tr = tr1, sc = sc1), F2_east10_1 = list(tr = tr2, sc = sc2))
ok_par <- TRUE; ok_acc <- TRUE; mx_lp <- 0; nrun <- 0L
for (nm in names(fixtures)) {
  tr <- fixtures[[nm]]$tr; sc <- fixtures[[nm]]$sc
  t0 <- as.integer(round(tr$Nnode * 0.35))
  for (k in c(0, 1, Inf)) {
    kk <- k
    lkA <- function(p, d) A$lik_ps(p, d, kk)
    lkB <- ps_lik(kk, A$lik_ps)
    set.seed(42)
    rA <- suppressMessages(bgmyc.singlephy(tr, mcmc = 20000, burnin = 2000, thinning = 20,
                                           py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                           scale = sc, start = c(1, 1, t0), likelihood = lkA))
    set.seed(42)
    rB <- suppressMessages(bgmyc.singlephy(tr, mcmc = 20000, burnin = 2000, thinning = 20,
                                           py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                           scale = sc, start = c(1, 1, t0), likelihood = lkB))
    pA <- rA[["par"]]; pB <- rB[["par"]]
    ip <- identical(unname(pA[, 1:3]), unname(pB[, 1:3]))
    ia <- identical(rA[["accept"]], rB[["accept"]])
    dl <- max(abs(pA[, 4] - pB[, 4]))
    ok_par <- ok_par && ip; ok_acc <- ok_acc && ia; mx_lp <- max(mx_lp, dl); nrun <- nrun + 1L
    st <- ps_stat(lkB)
    say(nm, " k=", kk, ": выборок ", nrow(pA), " | par identical ", ip,
        " | accept identical ", ia, " | max|dlogpost| ", sprintf("%.3e", dl),
        " | accept ", paste(sprintf("%.3f", rB[["accept"]]), collapse="/"),
        " | t med ", median(pB[, 3]),
        " | кэш built ", st$built, " hit ", st$hit, " fb ", st$fb, " rebuild ", st$rebuild)
  }
}
gates <- c(G4_par_identical = ok_par, G4_accept_identical = ok_acc, G4_logpost = mx_lp <= 1e-8)
say("наблюдаемое: пар цепей ", nrun, " | max|dlogpost| ", sprintf("%.3e", mx_lp),
    " (допуск 1e-8) | par identical ", ok_par, " | accept identical ", ok_acc)
for (g in names(gates)) say(g, " ", if (gates[[g]]) "TRUE" else "FALSE")
fg <- file.path(BN, "k5_gates_chain.txt")
writeLines(LOG$lines, fg, useBytes = TRUE)
tx <- readLines(fg)
mm <- regmatches(tx, regexec("^([A-Za-z0-9_]+) (TRUE|FALSE)$", tx))
keep <- lengths(mm) == 3L
got <- vapply(mm[keep], function(z) z[2L], character(1))
val <- vapply(mm[keep], function(z) z[3L], character(1))
if (length(got) != length(gates)) {
  cat("ПАРСЕР: строк ", length(got), " при гейтах ", length(gates), "\n"); print(table(got))
}
stopifnot(length(got) == length(gates), setequal(got, names(gates)),
          all(val[match(names(gates), got)] == ifelse(gates, "TRUE", "FALSE")))
if (!all(gates)) stop("ГЕЙТ НЕ ПРОЙДЕН: ", paste(names(gates)[!gates], collapse = ", "))
say("ГЕЙТ G4 ПРОЙДЕН (", length(gates), " шт.)")
writeLines(LOG$lines, fg, useBytes = TRUE)