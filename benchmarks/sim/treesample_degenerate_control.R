## ══ 1.5d-iv (продолжение): контроль одиночного дерева ════════════════════════
## bgmyc.chains() возвращает класс, не принимаемый bgmyc.partitions();
## контроль ставим через bgmyc.multiphylo(list(tree)) -> multibgmyc.
## Конфигурация та же, что объявлена в treesample_degenerate.R.
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO,"benchmarks","sim")
ND <- file.path(REPO,"benchmarks","notes")
options(warnPartialMatchDollar = TRUE)
LOG <- file.path(ND,"treesample_degenerate.txt")
out <- if (file.exists(LOG)) readLines(LOG, warn=FALSE) else character(0)
say <- function(...){ s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes=TRUE) }
say("\n── продолжение: контроль одиночного дерева. ", format(Sys.time()), " ──")

D <- read.csv(file.path(SD,"treesample_degenerate.csv")); print(D)
if (!any(D$degenerate)) stop("вырожденных пулов нет — контроль не нужен")
sd <- as.integer(D$seed[D$degenerate][1])
say("первый вырожденный пул: seed ", sd)

n <- 50L; k <- 5L; labs <- paste0("t", seq_len(n))
cfg <- list(mcmc=20000L, burnin=2000L, thinning=20L, py1=0, py2=1.5,
            pc1=0, pc2=2, t1=2, t2=NULL, scale=c(20,10,5), cores=1L)
set.seed(sd)
trs <- lapply(seq_len(k), function(i) { t <- ape::rcoal(n); t$tip.label <- sample(labs); t })
res <- do.call(bGMYC4::bgmyc.multiphylo, c(list(multiphylo=trs, seed=1000L+sd), cfg))
p <- bGMYC4::bgmyc.partitions(res); m <- bGMYC4::bgmyc.median(p)
say("пул воспроизведён: кластеров ", m[["n_clusters"]],
    "; expected VI ", round(m[["expected_vi"]],4), "; U ", p[["n_unique"]])
stopifnot(m[["n_clusters"]] == D$n_clusters[D$seed == sd])

say("\n── что возвращает bgmyc.chains (нужно для 2.1) ──")
rc <- bGMYC4::bgmyc.chains(trs[[1L]], mcmc=2000L, burnin=200L, thinning=10L,
                           py1=0, py2=1.5, pc1=0, pc2=2, t1=2, t2=NULL,
                           scale=c(20,10,5), nchains=2L, cores=1L, seed=1L)
say("class = ", paste(class(rc), collapse=" / "))
say(paste(capture.output(str(rc, max.level=1)), collapse="\n"))

say("\n── КРИТЕРИЙ 2: одиночное дерево через multiphylo(list(.)) ──")
r1 <- do.call(bGMYC4::bgmyc.multiphylo, c(list(multiphylo=list(trs[[1L]]), seed=777L), cfg))
say("class(r1) = ", paste(class(r1), collapse=" / "))
p1 <- bGMYC4::bgmyc.partitions(r1); m1 <- bGMYC4::bgmyc.median(p1)
say("одиночное дерево: кластеров ", m1[["n_clusters"]],
    "; expected VI ", round(m1[["expected_vi"]],4), "; U ", p1[["n_unique"]])
w1 <- tryCatch({ bGMYC4::bgmyc.treesample(trs, median=m1, thresholds=0.2, n_pairs=40); FALSE },
               warning = function(wn) grepl("degenerate", conditionMessage(wn)))
say("предупреждение о вырожденности на одиночной медиане: ", w1)
stopifnot(m1[["n_clusters"]] > 2L, !w1)
say("КРИТЕРИЙ 2: одиночное дерево не вырождено, предупреждения нет — ПРОЙДЕНО")
say("\nВЫВОД: вырожденная медиана — свойство КОНФЛИКТА пула, не ответа модели.")
say("Готово: ", format(Sys.time()))