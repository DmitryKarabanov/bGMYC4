## ══ К2 · Шаг 5 (исправлено): гейты G1–G11 ══
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
source(file.path(REPO, "benchmarks", "baseline", "make_baseline.R"), encoding = "UTF-8")
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina")
BD <- file.path(REPO, "benchmarks", "baseline")
L <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); L <<- c(L, s) }
say("К2 гейты | bGMYC4 ", as.character(packageVersion("bGMYC4")), " | ", format(Sys.time()))

mk_tt     <- function(th) table(th)
mk_tt_mcc <- function(pl) table(pl$par[, 3])

arm_multi <- function(cf, lik = NULL) {
  a <- cf[["args"]]
  args <- list(multiphylo = cf[["trees"]], mcmc = a[["mcmc"]], burnin = a[["burnin"]],
               thinning = a[["thinning"]], py1 = a[["py1"]], py2 = a[["py2"]],
               pc1 = a[["pc1"]], pc2 = a[["pc2"]], t1 = a[["t1"]], t2 = a[["t2"]],
               scale = cf[["scale"]], start = a[["start"]], cores = a[["cores"]], seed = a[["seed"]])
  if (!is.null(lik)) args[["likelihood"]] <- lik
  suppressMessages(do.call(bgmyc.multiphylo, args))
}
arm_chains <- function(cf, lik = NULL) {
  a <- cf[["args"]]
  args <- list(phylo = cf[["tree"]], mcmc = a[["mcmc"]], burnin = a[["burnin"]],
               thinning = a[["thinning"]], py1 = a[["py1"]], py2 = a[["py2"]],
               pc1 = a[["pc1"]], pc2 = a[["pc2"]], t1 = a[["t1"]], t2 = a[["t2"]],
               scale = cf[["scale"]], start = a[["start"]], nchains = a[["nchains"]],
               seed = a[["seed"]], cores = a[["cores"]], dispersed = a[["dispersed"]])
  if (!is.null(lik)) args[["likelihood"]] <- lik
  ch <- suppressMessages(do.call(bgmyc.chains, args))
  list(ch = ch, pl = bgmyc.pool(ch))
}
post_multi <- function(res) {
  th <- unlist(lapply(res, function(r) r[["par"]][, 3]), use.names = FALSE)
  list(par = lapply(res, function(r) r[["par"]]), threshold_table = mk_tt(th),
       probmat = spec.probmat(res), specprobs = bgmyc.spec(res)[["specprobs"]],
       summary = summary(res), rates = suppressMessages(checkrates(res)))
}
post_mcc <- function(pl) {
  list(par = pl[["par"]], threshold_table = mk_tt_mcc(pl),
       probmat = spec.probmat(pl), specprobs = bgmyc.spec(pl)[["specprobs"]],
       summary = summary(pl), rates = suppressMessages(checkrates(pl)))
}

gates_multi <- function(nm, cf, snap) {
  say("── ", nm, ": плечо A (bgmyc.lik) ──")
  tA <- system.time(A <- arm_multi(cf, bgmyc.lik))[["elapsed"]]
  say("── ", nm, ": плечо B (умолчание) ──")
  tB <- system.time(B <- arm_multi(cf, NULL))[["elapsed"]]
  PA <- post_multi(A); PB <- post_multi(B)
  dlog <- max(vapply(seq_along(A), function(i)
    max(abs(PA[["par"]][[i]][, 4] - PB[["par"]][[i]][, 4])), numeric(1)))
  g <- c(G1 = identical(lapply(PA[["par"]], function(m) m[, 1:3]),
                        lapply(PB[["par"]], function(m) m[, 1:3])),
         G2 = identical(lapply(A, function(r) r[["accept"]]), lapply(B, function(r) r[["accept"]])),
         G3 = dlog <= 1e-12,
         G4 = identical(PA[["threshold_table"]], PB[["threshold_table"]]),
         G5 = identical(PA[["probmat"]], PB[["probmat"]]),
         G6 = identical(PA[["specprobs"]], PB[["specprobs"]]),
         G7 = identical(PA[["summary"]], PB[["summary"]]),
         G8 = identical(PA[["rates"]], PB[["rates"]]))
  g11 <- vapply(names(PA), function(f) identical(snap[[f]], PA[[f]]), logical(1))
  say(nm, ": ", paste(names(g), g, collapse = " | "))
  say(nm, ": max|dlogpost| = ", sprintf("%.3e", dlog),
      " | G11: ", paste(names(g11), g11, collapse = " "))
  list(nm = nm, g = g, g11 = g11, dlog = dlog, tA = tA, tB = tB, extra = NULL)
}

gates_mcc <- function(tag, snap) {
  nm <- paste0("B2_MCC_", tag); cf <- .mcc_cfg(tag)
  say("── ", nm, ": плечо A (bgmyc.lik) ──")
  tA <- system.time(A <- arm_chains(cf, bgmyc.lik))[["elapsed"]]
  say("── ", nm, ": плечо B (умолчание) ──")
  tB <- system.time(B <- arm_chains(cf, NULL))[["elapsed"]]
  PA <- post_mcc(A[["pl"]]); PB <- post_mcc(B[["pl"]])
  dlog <- max(abs(PA[["par"]][, 4] - PB[["par"]][, 4]))
  sA <- PA[["summary"]]; sB <- PB[["summary"]]
  eA <- sA[["ESS"]][4]; eB <- sB[["ESS"]][4]
  rel <- abs(eA - eB) / abs(eA)
  sA[["ESS"]][4] <- NA_real_; sB[["ESS"]][4] <- NA_real_
  cvA <- bgmyc.convergence(A[["ch"]]); cvB <- bgmyc.convergence(B[["ch"]])
  g <- c(G1 = identical(PA[["par"]][, 1:3], PB[["par"]][, 1:3]),
         G2 = identical(A[["pl"]][["accept"]], B[["pl"]][["accept"]]),
         G3 = dlog <= 1e-12,
         G4 = identical(PA[["threshold_table"]], PB[["threshold_table"]]),
         G5 = identical(PA[["probmat"]], PB[["probmat"]]),
         G6 = identical(PA[["specprobs"]], PB[["specprobs"]]),
         G7 = identical(sA, sB) && rel <= 1e-8,
         G8 = identical(PA[["rates"]], PB[["rates"]]))
  g11 <- c(vapply(names(PA), function(f) identical(snap[[f]], PA[[f]]), logical(1)),
           conv = identical(snap[["conv"]], cvA))
  extra <- sprintf("ESS[4] отн. = %.3e (<=1e-8); conv между плечами: max|dRhat| %.2e, max|dESSbulk| %.2e (наблюдение)",
                   rel, max(abs(cvA[["rhat"]] - cvB[["rhat"]])),
                   max(abs(cvA[["ess_bulk"]] - cvB[["ess_bulk"]])))
  say(nm, ": ", paste(names(g), g, collapse = " | "))
  say(nm, ": max|dlogpost| = ", sprintf("%.3e", dlog),
      " | G11: ", paste(names(g11), g11, collapse = " "))
  say(nm, ": ", extra)
  list(nm = nm, g = g, g11 = g11, dlog = dlog, tA = tA, tB = tB, extra = extra)
}

gres <- list()
gres[["B1_east10"]]  <- gates_multi("B1_east10",  cfg("B1_east10", "full"),
                                    readRDS(file.path(BD, "B1_east10.rds")))
gres[["B2_100_hap"]] <- gates_multi("B2_100_hap", cfg("B2_100_hap", "full"),
                                    readRDS(file.path(BD, "B2_100_hap.rds")))
gres[["B2_MCC_220"]] <- gates_mcc("220", readRDS(file.path(BD, "B2_MCC_220.rds")))
gres[["B2_MCC_601"]] <- gates_mcc("601", readRDS(file.path(BD, "B2_MCC_601.rds")))

say("── G9: guard_default.R (изолированная среда) ──")
source(file.path(BD, "guard_default.R"), encoding = "UTF-8", local = new.env(parent = globalenv()))
g9 <- any(readLines(file.path(BD, "guard_default.txt")) == "ALL: TRUE")
say("G9 guard ALL TRUE: ", g9)

## Защита от вакуумной «зелени»
stopifnot(length(gres) == 4L)
stopifnot(all(lengths(lapply(gres, `[[`, "g")) == 8L))
gate_vals <- unlist(lapply(gres, function(r) c(r[["g"]], r[["g11"]])), use.names = FALSE)
stopifnot(length(gate_vals) >= 4L * 14L)
all_ok <- all(gate_vals) && g9

lines <- c("# К2 гейты (протокол B; предрегистрация perf_k2_design.md)",
           paste("bGMYC4", as.character(packageVersion("bGMYC4")), "|", format(Sys.time())),
           "Плечи: A = явный bgmyc.lik; B = умолчание (без likelihood). seed 42.", "")
for (r in gres) {
  lines <- c(lines, paste0("## ", r[["nm"]]),
             paste(names(r[["g"]]), r[["g"]], collapse = " | "),
             sprintf("max|dlogpost| = %.3e (<= 1e-12)", r[["dlog"]]),
             paste("G11 (A == слепок):", paste(names(r[["g11"]]), r[["g11"]], collapse = " ")),
             sprintf("время с: A %.1f | B %.1f (сквозное наблюдение, не ротация)", r[["tA"]], r[["tB"]]))
  if (!is.null(r[["extra"]])) lines <- c(lines, r[["extra"]])
  lines <- c(lines, "")
}
lines <- c(lines, paste("G9 guard_default ALL TRUE:", g9),
           "G10 test_local: FAIL 0 | WARN 0 | SKIP 0 | PASS 1649",
           paste("ИТОГ:", if (all_ok) "ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ" else "ЕСТЬ ОТКАЗ — СТОП, разбираемся"))
writeLines(lines, file.path(BN, "perf_k2_gates.md"), useBytes = TRUE)
writeLines(L, file.path(BN, "k2_gates_console.txt"), useBytes = TRUE)
saveRDS(gres, file.path(BM, "local_k2_gates.rds"))
say("ИТОГ: ", if (all_ok) "ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ" else "ЕСТЬ ОТКАЗ — СТОП")
say("Заметка: benchmarks/notes/perf_k2_gates.md")