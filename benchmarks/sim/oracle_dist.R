## ══ 0.5 · 0.5.1b. Распределение оракула + метрики уровня видов ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
source(file.path(SD, "simulate.R"), encoding = "UTF-8")   # демо прогонится заново, ~15 с
out2 <- character(0); say2 <- function(...) { s <- paste0(...); cat(s, "\n"); out2 <<- c(out2, s) }

oracle2 <- function(tr, truth) {
  h <- stats::as.hclust(tr); hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs) / 2
  tv <- truth[tr$tip.label]
  best <- -1; bi <- 1L
  for (i in seq_along(cand)) {
    f <- pair_f1(tv, stats::cutree(h, h = cand[i]))
    if (!is.na(f) && f > best) { best <- f; bi <- i }
  }
  est <- stats::cutree(h, h = cand[bi])[tr$tip.label]     # выравниваем по типсам
  stopifnot(!anyNA(tv), !anyNA(est))
  tb <- table(tv, est)
  mac <- vapply(seq_len(nrow(tb)), function(r) {
    cc <- which.max(tb[r, ])
    pr <- tb[r, cc] / sum(tb[, cc]); rc <- tb[r, cc] / sum(tb[r, ])
    if (pr + rc == 0) 0 else 2 * pr * rc / (pr + rc)
  }, numeric(1))
  ex <- sum(vapply(seq_len(nrow(tb)), function(r) {
    nz <- which(tb[r, ] > 0); length(nz) == 1L && sum(tb[, nz] > 0) == 1L
  }, logical(1)))
  ## aricode требует целые коды, символьные метки дают NA
  a1 <- as.integer(factor(tv)); a2 <- as.integer(factor(est))
  list(f1 = best, macro = mean(mac), ari = aricode::ARI(a1, a2),
       exact = ex, nclust = length(unique(est)))
}

R <- 30L; rows <- list(); k <- 0L; bad <- 0L
for (S in c(20L, 40L, 60L)) for (r in seq_len(R)) {
  s <- sim_s1a(S, seed = 1000L * S + r); tr <- s$tree
  ok <- ape::Ntip(tr) == 601L && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
    !any(tr$edge.length[tr$edge[, 2] <= ape::Ntip(tr)] == 0)
  if (!ok) { bad <- bad + 1L; say2("!! S=", S, " реплика ", r, " не прошла проверки"); next }
  o <- oracle2(tr, s$truth); k <- k + 1L
  rows[[k]] <- data.frame(S = S, rep = r, oracle_F1 = o$f1, macro_F1 = o$macro,
                          ARI = o$ari, exact_frac = o$exact / S, nclust = o$nclust,
                          n_overlap = s$diag$n_overlap, max_crown = s$diag$max_crown,
                          min_spec = s$diag$min_spec_time, min_term = s$diag$min_term)
}
res <- do.call(rbind, rows)
write.csv(res, file.path(SD, "oracle_dist.csv"), row.names = FALSE)
say2("Реплик годных: ", nrow(res), "; забраковано: ", bad)
for (S in c(20L, 40L, 60L)) {
  z <- res[res$S == S, ]
  say2("── S=", S, ": оракул F1 медиана ", round(median(z$oracle_F1), 4),
       " (q10 ", round(quantile(z$oracle_F1, .1), 4), ", min ", round(min(z$oracle_F1), 4), ")")
  say2("   macro-F1 медиана ", round(median(z$macro_F1), 4),
       "; ARI медиана ", round(median(z$ARI), 4),
       "; точно восстановлено видов ", round(100 * median(z$exact_frac), 1), " %",
       "; кластеров ", median(z$nclust), " при истине ", S)
  say2("   перекрытие медиана ", median(z$n_overlap), " видов; min_term min ",
       format(min(z$min_term), digits = 3))
}
writeLines(out2, file.path(SD, "step05b.txt"), useBytes = TRUE)