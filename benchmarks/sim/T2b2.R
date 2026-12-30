main <- function() {
  SD <- "C:/GEN/bGMYC4/benchmarks/sim"
  con <- file(file.path(SD, "step_t2b_decision.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  tab <- read.csv(file.path(SD, "s24x_t2_kappa_scan.csv"))
  stopifnot(nrow(tab) == 240L)
  fb <- tapply(tab$F1_best, tab$name, function(x) max(x) - min(x))
  stopifnot(all(fb == 0))
  order_k <- c("0", "1", "10", "Inf")
  nm <- sort(unique(tab$name))
  M <- matrix(NA_real_, length(nm), 4, dimnames = list(nm, order_k))
  for (kl in order_k) { s <- tab[tab$klabel == kl, ]; M[s$name, kl] <- s$F1_ml }
  means <- colMeans(M)
  cat("среднее F1_ml по κ:\n"); print(round(means, 4))
  best <- max(means); cand <- order_k[means >= best - 0.01]
  succ <- nm[M[, "Inf"] >= 0.95]
  drop_succ <- vapply(cand, function(kl) mean(M[succ, kl]) - mean(M[succ, "Inf"]), numeric(1))
  safe <- cand[drop_succ >= -0.02]
  kstar <- if (length(safe)) order_k[max(match(safe, order_k))] else "Inf"
  cat("кандидаты (ε=0.01):", paste(cand, collapse = ","), "| успехов ∞:", length(succ), "\n")
  cat("успехи ∞:", paste(succ, collapse = ", "), "\n")
  cat("просадка на успехах ∞:\n"); print(round(drop_succ, 4))
  cat("κ* =", kstar, "\n")
  d <- M[, kstar] - M[, "Inf"]
  cat("вылечено (Δ≥+0.05):", round(mean(d >= 0.05), 3),
      "| повреждено (Δ≤−0.05):", round(mean(d <= -0.05), 3), "\n")
  cat("медиана F1_ml по κ:\n"); print(round(apply(M, 2, median), 4))
  cat("среднее по S (κ*):\n")
  print(round(tapply(tab$F1_ml[tab$klabel == kstar], tab$S[tab$klabel == kstar], mean), 4))
  cat("средний зазор до оракула (κ*):",
      round(mean(tab$F1_best[tab$klabel == kstar] - tab$F1_ml[tab$klabel == kstar]), 4), "\n")
  cat("\nсправочно: просадка на успехах для всех κ:\n")
  print(round(vapply(order_k, function(kl) mean(M[succ, kl]) - mean(M[succ, "Inf"]), numeric(1)), 4))
  saveRDS(list(kstar = kstar, means = means, M = M, succ = succ),
          file.path(SD, "s24x_t2_decision.rds"))
  cat("\nСохранено: step_t2b_decision.txt, s24x_t2_decision.rds\n")
}
main()