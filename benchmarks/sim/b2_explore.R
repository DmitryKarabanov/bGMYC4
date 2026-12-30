main <- function() {
  SD <- "C:/GEN/bGMYC4/benchmarks/sim"
  con <- file(file.path(SD, "step_b2.txt"), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  w <- read.csv(file.path(SD, "s24x_b1_kappa_scan.csv"))
  v <- read.csv(file.path(SD, "s24x_t2_kappa_scan.csv"))
  tab <- rbind(w, v); nm <- sort(unique(tab$name))
  get <- function(kl, col) { s <- tab[tab$klabel == kl, ]; setNames(s[[col]], s$name)[nm] }
  F1k <- get("1", "F1_ml"); F1i <- get("Inf", "F1_ml")
  tk <- get("1", "t_ml"); ti <- get("Inf", "t_ml")
  kk <- get("1", "k_ml"); ki <- get("Inf", "k_ml"); S <- get("Inf", "S")
  d <- F1k - F1i
  lab <- ifelse(d <= -0.05, "damage", ifelse(d >= 0.05, "cure", "neutral"))
  shift <- abs(tk - ti); direction <- sign(tk - ti)
  cat("фикстур:", length(nm), "\n"); print(table(lab))
  cat("\nпо shift:\n")
  print(table(cut(shift, c(-1, 0, 5, 15, 1e3), labels = c("0", "1-5", "6-15", ">15")), lab))
  cat("\nпо direction (−1 ниже, +1 выше, 0 равно):\n"); print(table(direction, lab))
  cat("\nпо S:\n"); print(table(S, lab))
  cat("\nпо k_inf:\n")
  print(table(cut(ki, c(0, 10, 25, 50, 1e3), labels = c("≤10", "11-25", "26-50", ">50")), lab))
  safe <- tk >= ti; n_cure <- sum(lab == "cure")
  cat("\nкандидат 'safe iff t_k1 >= t_inf':\n")
  cat("safe:", sum(safe), "| повреждений среди safe:", sum(lab == "damage" & safe),
      "| доля повреждений среди safe:", round(mean(lab[safe] == "damage"), 4), "\n")
  cat("сохранено лечений:", sum(lab == "cure" & safe), "/", n_cure,
      "=", round(sum(lab == "cure" & safe) / n_cure, 4), "\n")
  dd <- data.frame(name = nm, S = S, shift = shift, dir = direction, k_inf = ki, k_k1 = kk,
                   F1_inf = round(F1i, 3), F1_k1 = round(F1k, 3), d = round(d, 3), lab = lab)
  cat("\nповреждения:\n"); print(dd[lab == "damage", ], row.names = FALSE)
  write.csv(dd, file.path(SD, "b2_predictors.csv"), row.names = FALSE)
  cat("\nСохранено: b2_predictors.csv, step_b2.txt\n")
}
main()