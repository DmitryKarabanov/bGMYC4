## 2.1c-prep: как устроен механизм разбиений. ПАКЕТ НЕ МЕНЯЕТСЯ, MCMC короткий.
REPO <- "C:/GEN/bGMYC4"; ND <- file.path(REPO, "benchmarks", "notes")
LOG <- file.path(ND, "partitions_probe.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
cap <- function(expr) for (l in capture.output(expr)) say(l)

library(bGMYC4)
say("2.1c-prep. Старт: ", format(Sys.time()))
say("bGMYC4 ", as.character(packageVersion("bGMYC4")))

set.seed(123); data(east10)
res <- suppressMessages(bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 20))

say("\n=== str singlebgmyc (max.level 1) ===")
cap(str(res, max.level = 1))

say("\n=== mrca: длина и первые элементы ===")
say("length(res$mrca) = ", length(res$mrca))
cap(str(res$mrca[seq_len(min(5, length(res$mrca)))], max.level = 2))

say("\n=== par: первые строки ===")
cap(print(head(res$par, 3)))

say("\n=== bgmyc.partitions: структура результата ===")
p <- bgmyc.partitions(res)
cap(str(p, max.level = 2))
say("names(p): ", paste(names(p), collapse = ", "))

say("\n=== тело bgmyc.partitions ===")
cap(print(bgmyc.partitions))

say("\n=== функции пакета: разбиения/типсы/узлы ===")
ns <- asNamespace("bGMYC4")
allf <- ls(ns, all.names = TRUE)
say(paste(allf[grepl("part|spec|probmat|cluster|tip|below|mrca", allf, ignore.case = TRUE)],
          collapse = ", "))

say("\nГотово: ", format(Sys.time()))