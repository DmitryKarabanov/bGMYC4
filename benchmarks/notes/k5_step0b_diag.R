## ══ К5 · Шаг 0b (ред. 2): механизм отклонения sum(sv) != Nnode + монотонный контроль.
## ══ Ред. 2: избыток разложен по типам узлов (0/1/2) — полная бухгалтерия двойного счёта.
## ══ Без MCMC, без таймингов. Артефакт: notes/k5_step0b_diag.txt
REPO <- "C:/GEN/bGMYC4"
BN <- file.path(REPO, "benchmarks", "notes")
BM <- file.path(REPO, "benchmarks", "bosmina")
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); LOG$lines <- c(LOG$lines, s) }

diag_one <- function(nm, tr) {
  Ntip <- length(tr$tip.label); NN <- tr$Nnode
  il <- tr$edge.length[tr$edge[, 2] > Ntip]
  bt0 <- ape::branching.times(tr)
  ei <- tr$edge[tr$edge[, 2] > Ntip, , drop = FALSE]
  nonmono <- sum(bt0[as.character(ei[, 2])] > bt0[as.character(ei[, 1])])
  bt <- -bt0; bt[bt > -1e-6] <- -1e-6; names(bt) <- NULL   # дословно как в dataprep
  ord_bt <- order(bt)
  dat <- bgmyc.dataprep(tr)
  dev <- numeric(NN); exc <- integer(NN); mis <- integer(NN)
  nmr <- logical(NN); ny <- integer(NN)
  e0 <- integer(NN); e1 <- integer(NN); e2 <- integer(NN)
  for (ti in 2:NN) {
    sv <- dat[["list.s.nod"]][[ti]]
    cs <- colSums(sv)
    nodj <- dat[["nod.types"]][[ti]][ord_bt]
    ex <- pmax(cs - 1, 0)
    dev[ti] <- sum(cs) - NN
    exc[ti] <- sum(ex)
    mis[ti] <- sum(cs == 0)
    nmr[ti] <- any(cs > 1 & nodj == 2)     # вложенный MRCA
    ny[ti]  <- sum(cs > 1 & nodj == 0)     # Юла-узлы в nested (штуки, для преемственности)
    e0[ti]  <- sum(ex[nodj == 0])          # избыток от Юла-узлов
    e1[ti]  <- sum(ex[nodj == 1])          # избыток от узлов типа 1 (два nested-набора)
    e2[ti]  <- sum(ex[nodj == 2])          # избыток от вложенных MRCA
  }
  stopifnot(all(dev == exc - mis), all(exc == e0 + e1 + e2))
  aff <- which(dev != 0); nmw <- which(nmr)
  say(nm, ": Ntip ", Ntip, " | Nnode ", NN,
      " | отр. внутр. рёбер ", sum(il < 0),
      " (min ", sprintf("%.6f", min(il)), ")",
      " | немонотонностей высот ", nonmono)
  say("   порогов с dev!=0: ", length(aff),
      if (length(aff)) paste0(" | t ", min(aff), "..", max(aff),
                              " | dev ", sprintf("%+g", min(dev[aff])),
                              "..", sprintf("%+g", max(dev[aff]))) else "",
      " | порогов со вложенными MRCA: ", length(nmw),
      if (length(nmw)) paste0(" | t ", min(nmw), "..", max(nmw)) else "")
  say("   бухгалтерия избытка: всего ", sum(exc),
      " = Юла(тип 0) ", sum(e0), " + тип 1 ", sum(e1), " + MRCA(тип 2) ", sum(e2),
      " | пропуски ", sum(mis), " | Юла-узлов двойного счёта (шт) ", sum(ny),
      " | max dev на порог ", sprintf("%+g", max(dev)))
  hi <- which(!nmr & dev != 0)
  say("   порогов без вложенных MRCA, но с dev!=0: ", length(hi),
      " | избыток тип1+тип2 на них ", sum(e1[hi] + e2[hi]), " (ожидание 0)")
  invisible(NULL)
}

data(east10, package = "bGMYC4", envir = environment())
diag_one("CONTROL_east10_1", east10[[1]])
f <- file.path(BM, "mcc_full.rds")
if (!file.exists(f)) stop("нет mcc_full.rds — диагностика F4 невозможна")
diag_one("F4_MCC_601", readRDS(f))
say("Якоря 1.6 для MCC-601 (сверяем, не подгоняем): 16 отр. рёбер / min -0.294808 / ",
    "16 немонотонностей / 268 t со вложенными MRCA / t 126..443.")
writeLines(LOG$lines, file.path(BN, "k5_step0b_diag.txt"), useBytes = TRUE)