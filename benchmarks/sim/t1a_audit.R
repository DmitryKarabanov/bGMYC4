# ── T1a (исправлено): инвентарь цепей κ=0 пакетными движками (без MCMC) ──
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
ess_bulk <- getFromNamespace(".ess_bulk", "bGMYC4")
ess_tail <- getFromNamespace(".ess_tail", "bGMYC4")
rhat_imp <- getFromNamespace(".rhat",     "bGMYC4")

files <- c(
  S40_r2_k0   = "local_s24e_chains_S40_r2_k0_200k.rds",
  S20_r1_k0   = "local_s24f_chains_S20_r1_k0_200k.rds",
  S40_r1_k0   = "local_s24f_chains_S40_r1_k0_200k.rds",
  S40_r2_kInf = "local_s24d_chains_S40_r2.rds"   # контраст κ=∞ @50k
)

main <- function() {
  con <- file(file.path(SD, "step_t1a.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  cat("T1a:", format(Sys.time()), "| bGMYC4",
      as.character(packageVersion("bGMYC4")), "\n")
  rows <- list()
  for (nm in names(files)) {
    ch <- readRDS(file.path(SD, files[[nm]]))
    if (nm == "S40_r2_kInf") ch <- ch[seq_len(4)]
    stopifnot("ожидаю список singlebgmyc с матрицей par" =
                is.list(ch) && all(vapply(ch, function(r) is.matrix(r[["par"]]), logical(1))))
    P <- ch[[1]][["par"]]
    if (ncol(P) != 4L) stop("par: ncol=", ncol(P), " — ожидалось 4 (py,pc,t,logpost)")
    cn <- colnames(P)
    if (is.null(cn) || any(!nzchar(cn))) cn <- c("py", "pc", "t", "logpost")
    cat("\n==", nm, "== цепей:", length(ch), "| n/цепь:", nrow(P),
        "| столбцы:", paste(cn, collapse = "/"), "\n")
    for (j in seq_along(ch))
      cat("  accept цепь", j, ":",
          paste(format(ch[[j]][["accept"]], digits = 3), collapse = " / "), "\n")
    for (k in seq_along(cn)) {
      M   <- do.call(cbind, lapply(ch, function(r) r[["par"]][, k]))
      eb  <- ess_bulk(M); et <- ess_tail(M); rh <- rhat_imp(M)
      eb1 <- vapply(ch, function(r) ess_bulk(r[["par"]][, k]), numeric(1))
      ok  <- is.finite(eb) && eb >= 400 && is.finite(rh) && rh < 1.01
      if (k != 3L) ok <- ok && is.finite(et) && et >= 400  # t: tail сообщается, не воротится
      rows[[length(rows) + 1L]] <- data.frame(
        fixture = nm, param = cn[k], ESS_bulk = round(eb, 1),
        ESS_tail = round(et, 1), Rhat = round(rh, 5),
        ESS_bulk_min_chain = round(min(eb1), 1), gate = ok)
    }
  }
  if (!length(rows)) stop("аудит пуст — проверь структуру объектов")
  tab <- do.call(rbind, rows)
  cat("\n"); print(tab, row.names = FALSE, digits = 5)
  cat("\nФлаги (gate FALSE):\n"); print(tab[!tab$gate, ], row.names = FALSE)
  write.csv(tab, file.path(SD, "t1a_audit.csv"), row.names = FALSE)
  cat("\nСохранено: t1a_audit.csv, step_t1a.txt\n")
}
main()