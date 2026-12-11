## 2.1g-fix · Разбор ложной тревоги детерминизма + staging без повторного MCMC
REPO <- "C:/GEN/bGMYC4"
BD <- file.path(REPO, "benchmarks", "bosmina")
BASE <- file.path(REPO, "benchmarks", "baseline")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
LOG <- file.path(BD, "stepPoolSeedFix.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.1g-fix. Старт: ", format(Sys.time()))

snap <- readRDS(file.path(BASE, "B2_100_hap.rds"))
say("Имя измерения замороженной threshold_table: ",
    paste(names(dimnames(snap[["threshold_table"]])), collapse = "|"))
th <- unlist(lapply(snap[["par"]], function(p) p[, 3]), use.names = FALSE)
say("identical(table(th), frozen)   = ", identical(table(th), snap[["threshold_table"]]),
    "  (ожидаю TRUE)")
L <- list(th = th)
say("identical(table(L$th), frozen) = ", identical(table(L$th), snap[["threshold_table"]]),
    "  (ожидаю FALSE — воспроизводит баг)")
say("Имя измерения при table(L$th): ", paste(names(dimnames(table(L$th))), collapse = "|"))
say("Счётчики совпадают: ", identical(as.vector(table(th)), as.vector(table(L$th))))
say("all.equal(table(L$th), frozen):")
say(paste(capture.output(print(all.equal(table(L$th), snap[["threshold_table"]]))), collapse = "\n"))

# Staging: замороженные поля (подтверждены идентичными) + пересчитанные ESS + версия
su <- snap[["summary"]]
su$per_tree$ESS_py <- vapply(snap[["par"]], function(p) bGMYC4:::.ess_bulk(p[, 1]), numeric(1))
su$per_tree$ESS_pc <- vapply(snap[["par"]], function(p) bGMYC4:::.ess_bulk(p[, 2]), numeric(1))
su$per_tree$ESS_th <- vapply(snap[["par"]], function(p) bGMYC4:::.ess_bulk(p[, 3]), numeric(1))
ec <- c("ESS_py", "ESS_pc", "ESS_th")
say("\nESS медианы (заморозка, mcmcse): ",
    paste(round(apply(snap[["summary"]]$per_tree[, ec], 2, stats::median), 1), collapse = " / "))
say("ESS медианы (патч, Geyer):       ",
    paste(round(apply(su$per_tree[, ec], 2, stats::median), 1), collapse = " / "),
    "   (лог 2.1g давал 622.2 / 494.1 / 492.2)")
strip_ess <- function(s) { s$per_tree$ESS_py <- NULL; s$per_tree$ESS_pc <- NULL
s$per_tree$ESS_th <- NULL; s }
say("summary без ESS идентичен замороженному: ",
    identical(strip_ess(su), strip_ess(snap[["summary"]])))
staged <- snap
staged[["meta"]][["package_version"]] <- as.character(packageVersion("bGMYC4"))
staged[["summary"]] <- su
saveRDS(staged, file.path(BASE, "local_B2_100_hap_staged_440.rds"))
say("Staging сохранён: local_B2_100_hap_staged_440.rds")
say("Готово: ", format(Sys.time()))