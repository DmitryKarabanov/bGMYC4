REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO,"benchmarks","bosmina")
BASE <- file.path(REPO,"benchmarks","baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
LOG <- file.path(BD,"stepB3diag.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("B3 диагностика. Старт: ", format(Sys.time()))

D <- read.csv(file.path(BD,"local_b3_convergence.csv"), stringsAsFactors = FALSE)
D[["class"]] <- ifelse(D[["hard"]], "hard",
                       ifelse(grepl("^cspec_", D[["quantity"]]), "pair", "focal"))
D[["fail_rhat"]] <- !is.na(D[["gate_rhat"]]) & !D[["gate_rhat"]]
D[["fail_bulk"]] <- !is.na(D[["gate_bulk"]]) & !D[["gate_bulk"]]
D[["fail_tail"]] <- !is.na(D[["gate_tail"]]) & !D[["gate_tail"]]
F <- D[D[["fail_rhat"]] | D[["fail_bulk"]] | D[["fail_tail"]], ]
write.csv(F, file.path(BD,"local_b3_failures.csv"), row.names = FALSE)
say("Провалов всего: ", nrow(F), " (таблица с метками — в local_b3_failures.csv)")
rng <- function(v) if (length(v)) sprintf("%.4f–%.4f", min(v), max(v)) else "—"
for (tag in unique(D[["run"]])) {
  d <- D[D[["run"]] == tag, ]
  say("\n── ", tag, " ──")
  for (cl in c("hard","focal","pair")) {
    z <- d[d[["class"]] == cl, ]
    f <- z[z[["fail_rhat"]] | z[["fail_bulk"]] | z[["fail_tail"]], ]
    say(sprintf("  %-6s всего %3d; провалов %3d (R̂ %d, bulk %d, tail %d)",
                cl, nrow(z), nrow(f), sum(f[["fail_rhat"]]), sum(f[["fail_bulk"]]), sum(f[["fail_tail"]])))
    if (any(f[["fail_rhat"]])) say("        R̂ провалов: ", rng(f[["Rhat"]][f[["fail_rhat"]]]))
    if (any(f[["fail_bulk"]])) say("        bulk провалов: ", rng(f[["ESS_bulk"]][f[["fail_bulk"]]]))
  }
}
say("\n══ Per-chain ESS (различает «одна цепь застряла» vs «все медленные») ══")
for (tag in unique(D[["run"]])) {
  f <- file.path(BD, paste0("local_b3_chains_", tag, ".rds"))
  if (!file.exists(f)) { say(tag, ": цепи не найдены"); next }
  ch <- readRDS(f); say("\n── ", tag, " ──")
  for (j in seq_along(ch[["chains"]])) {
    p <- ch[["chains"]][[j]][["par"]]
    say(sprintf("  цепь %d: mean t %6.2f | sd t %5.2f | ESS_bulk py %5.0f pc %5.0f t %5.0f logpost %5.0f",
                j, mean(p[,3]), stats::sd(p[,3]),
                bGMYC4:::.ess_bulk(p[,1]), bGMYC4:::.ess_bulk(p[,2]),
                bGMYC4:::.ess_bulk(p[,3]), bGMYC4:::.ess_bulk(p[,4])))
  }
}
say("\n══ Инвентарь ESS производственного пула (одна цепь на дерево, 900 выборок) ══")
say("ВНИМАНИЕ: ворота 400 объявлялись для ПУЛА 4 цепей; здесь одна цепь — это инвентарь, не ворота.")
for (nm in c("B2_100_hap","B2_800_hap","B2_100_full")) {
  f <- file.path(BASE, paste0(nm, ".rds"))
  if (!file.exists(f)) { say(nm, ": нет локально — пропуск"); next }
  s <- readRDS(f)
  E <- t(vapply(s[["par"]], function(p) c(
    py = bGMYC4:::.ess_bulk(p[,1]), pc = bGMYC4:::.ess_bulk(p[,2]),
    t  = bGMYC4:::.ess_bulk(p[,3]), logpost = bGMYC4:::.ess_bulk(p[,4])), numeric(4)))
  write.csv(data.frame(tree = seq_len(nrow(E)), E),
            file.path(BD, paste0("b3_pool_ess_", nm, ".csv")), row.names = FALSE)
  say("\n", nm, ": деревьев ", nrow(E))
  for (cn in colnames(E)) say(sprintf("   %-8s мин %5.0f | медиана %5.0f | <400: %4d (%.1f%%) | <200: %4d",
                                      cn, min(E[,cn]), stats::median(E[,cn]), sum(E[,cn] < 400),
                                      100*mean(E[,cn] < 400), sum(E[,cn] < 200)))
}
say("\nГотово: ", format(Sys.time()))