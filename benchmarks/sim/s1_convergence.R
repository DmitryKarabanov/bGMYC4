## ══ 2.1e · Ворота сходимости на S1a: 6 фикстур × 4 цепи ═════════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Всё объявлено до прогона (см. шаг 2.1e в диалоге).
## Фикстуры: sim_s1a, зёрна 1000*S + rep (rep 1 совпадает с 0.5.2c).
## Цепи: 4 × 50000/5000/50, dispersed, seed 42, py[0,1.5], pc[0,2], t[2,Nnode],
##       likelihood = bgmyc.lik (дефолт). Scale: tune_s1a.csv (как в 0.5.2c).
## Якоря: chains_s1a.csv (0.5.2c, lik_fast) — мягкие, |Δthr|<=2, |Δpc|<=0.1.
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
options(warnPartialMatchDollar = TRUE)
source(file.path(SD, "simulate.R"), encoding = "UTF-8")  # даёт sim_s1a/pair_f1; детерминированно перезаписывает свой артефакт 0.5
LOG <- file.path(SD, "step21e.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.1e. Старт: ", format(Sys.time()))
say("bGMYC4 ", as.character(packageVersion("bGMYC4")), "; ape ", as.character(packageVersion("ape")))

# Ритуал п.10: проверить пакет и внутренние функции НА ВОРКЕРЕ до бенчмарка
cl0 <- parallel::makeCluster(1L)
okw <- parallel::clusterEvalQ(cl0, { suppressPackageStartupMessages(library(bGMYC4))
  all(c(".ess_basic", ".rhat", ".chain_quantities", ".threshold_clusters",
        ".tip_descendants") %in% ls(asNamespace("bGMYC4"), all.names = TRUE)) })
parallel::stopCluster(cl0)
stopifnot(isTRUE(okw[[1]]))
say("Проверка воркера: пакет и внутренние функции на месте")

SC <- list("20" = c(0.615, 49.639, 3.706),
           "40" = c(3.100, 72.344, 7.695),
           "60" = c(2.357, 42.130, 8.934))
anchor <- read.csv(file.path(SD, "chains_s1a.csv"))
dir.create(DM <- file.path(SD, "m21e"), showWarnings = FALSE)

# Время порога: медианная высота MRCA несинглтонных кластеров при t_med
tau_hat <- function(tr, r1, t_med) {
  n <- ape::Ntip(tr)
  desc <- bGMYC4:::.tip_descendants(tr)
  cid <- bGMYC4:::.threshold_clusters(r1, t_med, desc, n)
  bt <- ape::branching.times(tr)
  cl <- split(seq_len(n), cid)
  h <- vapply(cl, function(tt) {
    if (length(tt) < 2L) return(0)
    unname(bt[as.character(ape::getMRCA(tr, tt))])
  }, numeric(1))
  stats::median(h[h > 0])
}

# Пары в окне [0.5*tau, 2*tau] — правило bgmyc.treesample (1.5)
pick_pairs <- function(tr, tau, n_pairs = 200L, seed = 42L) {
  n <- ape::Ntip(tr)
  d <- ape::node.depth.edgelength(tr); ht <- max(d[seq_len(n)]) - d
  kids <- split(tr$edge[, 2L], tr$edge[, 1L])
  node_ids <- (n + 1L):(n + tr$Nnode)
  nchild <- vapply(node_ids, function(v) length(kids[[as.character(v)]]), integer(1))
  desc <- bGMYC4:::.tip_descendants(tr)
  pick <- function(ch) {
    if (ch <= n) return(ch)
    dd <- desc[[ch - n]]
    if (length(dd) == 1L) return(dd)
    sample(dd, 1L)
  }
  inwin <- which(ht[node_ids] >= 0.5 * tau & ht[node_ids] <= 2 * tau & nchild >= 2L)
  set.seed(seed)
  used <- if (length(inwin) > n_pairs) sample(inwin, n_pairs) else inwin
  if (!length(used)) return(matrix(integer(0), ncol = 2L))
  k_per <- max(1L, as.integer(ceiling(n_pairs / length(used))))
  do.call(rbind, lapply(used, function(v) {
    kk <- kids[[as.character(n + v)]]
    do.call(rbind, lapply(seq_len(k_per), function(z) {
      two <- if (length(kk) > 2L) sample(kk, 2L) else kk[1:2]
      c(pick(two[1L]), pick(two[2L]))
    }))
  }))
}

# Фокальные типсы по истине: крупнейший вид, вид размера 2, медианный вид, синглтон
focal_tips <- function(tv) {
  spp <- split(names(tv), tv)
  sz <- vapply(spp, length, integer(1))
  o <- order(sz, decreasing = TRUE)
  pick1 <- function(sp) sort(spp[[sp]])[1]
  f <- c(pick1(names(sz)[o[1]]))
  s2 <- sort(names(sz)[sz == 2L]); if (length(s2)) f <- c(f, pick1(s2[1]))
  f <- c(f, pick1(names(sz)[o[max(1L, length(o) %/% 2L)]]))
  s1 <- sort(names(sz)[sz == 1L]); if (length(s1)) f <- c(f, pick1(s1[1]))
  unique(f)
}

rows <- list(); k <- 0L; spot_ok <- NA; t_start <- Sys.time()
for (S in c(20L, 40L, 60L)) for (rep in 1:2) {
  tag <- sprintf("S%d_r%d", S, rep)
  say("\n══ ", tag, " (seed фикстуры ", 1000L * S + rep, ") ══")
  s <- sim_s1a(S, seed = 1000L * S + rep)
  tr <- s$tree; tv <- s$truth[tr$tip.label]
  say("типсов ", ape::Ntip(tr), "; истинных видов ", length(unique(tv)),
      "; синглтонов ", s$diag$n_singletons)
  
  ch <- suppressMessages(bgmyc.chains(tr, mcmc = 50000, burnin = 5000, thinning = 50,
                                      py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2, t1 = 2, t2 = NULL,
                                      scale = SC[[as.character(S)]], start = NULL, nchains = 4L, seed = 42,
                                      cores = 4L, dispersed = TRUE))
  saveRDS(ch, file.path(DM, paste0("chains_", tag, ".rds")))
  
  acc <- do.call(rbind, lapply(ch$chains, function(r) as.numeric(r$accept)))
  say("accept py/pc/t по цепям: ",
      paste(sprintf("%.3f/%.3f/%.3f", acc[, 1], acc[, 2], acc[, 3]), collapse = " | "))
  
  t_pool <- unlist(lapply(ch$chains, function(r) r$par[, 3]))
  t_med <- as.integer(round(stats::median(t_pool)))
  tau <- tau_hat(tr, ch$chains[[1]], t_med)
  focal <- focal_tips(tv)
  pr_ij <- pick_pairs(tr, tau)
  pr_lab <- if (nrow(pr_ij)) cbind(tr$tip.label[pr_ij[, 1]], tr$tip.label[pr_ij[, 2]]) else NULL
  say("t_med ", t_med, "; tau ", round(tau, 4), "; фокальных ", length(focal),
      "; пар ", nrow(pr_ij), "; sd(t) пула ", round(stats::sd(t_pool), 3))
  
  conv <- bgmyc.convergence(ch, focal_tips = focal, pairs = pr_lab)
  sm <- conv$summary
  hard_q <- c("py", "pc", "threshold", "logpost")
  tail_q <- c("py", "pc", "logpost")
  for (qi in seq_len(nrow(sm))) {
    qn <- sm[["parameter"]][qi]
    const <- is.na(sm[["Rhat"]][qi]) && is.na(sm[["ESS_bulk"]][qi])
    hard <- qn %in% hard_q
    k <- k + 1L
    rows[[k]] <- data.frame(fixture = tag, quantity = qn, hard = hard, constant = const,
                            Rhat = sm[["Rhat"]][qi], Rhat_basic = sm[["Rhat_basic"]][qi],
                            ESS_bulk = sm[["ESS_bulk"]][qi], ESS_tail = sm[["ESS_tail"]][qi],
                            ESS_bulk_min_chain = sm[["ESS_bulk_min_chain"]][qi],
                            gate_rhat = if (const) (if (hard) FALSE else NA) else isTRUE(sm[["Rhat"]][qi] < 1.01),
                            gate_bulk = if (const) (if (hard) FALSE else NA) else isTRUE(sm[["ESS_bulk"]][qi] >= 400),
                            gate_tail = if (const || !(qn %in% tail_q)) NA else isTRUE(sm[["ESS_tail"]][qi] >= 400),
                            stringsAsFactors = FALSE)
  }
  ih <- rows[[k]]$fixture == tag & rows[[k]]$hard   # не используется ниже, строки уже в rows
  d_fix <- do.call(rbind, rows)
  d_fix <- d_fix[d_fix[["fixture"]] == tag, ]
  say("жёсткие величины:")
  for (qn in hard_q) {
    z <- d_fix[d_fix[["quantity"]] == qn, ]
    say(sprintf("  %-10s Rhat %.4f | bulk %.0f | tail %s",
                qn, z[["Rhat"]], z[["ESS_bulk"]],
                ifelse(is.na(z[["ESS_tail"]]), "NA", sprintf("%.0f", z[["ESS_tail"]]))))
  }
  pp <- d_fix[grepl("^cspec_", d_fix[["quantity"]]), ]
  if (nrow(pp)) {
    inf <- pp[!pp[["constant"]], ]
    say("пары: всего ", nrow(pp), "; информативных ", nrow(inf),
        "; константных ", nrow(pp) - nrow(inf))
    if (nrow(inf)) say(sprintf(
      "  пары инф.: Rhat макс %.4f | bulk мин %.0f/медиана %.0f | tail мин %s",
      max(inf[["Rhat"]]), min(inf[["ESS_bulk"]]), stats::median(inf[["ESS_bulk"]]),
      ifelse(all(is.na(inf[["ESS_tail"]])), "все NA",
             sprintf("%.0f", min(inf[["ESS_tail"]], na.rm = TRUE)))))
  }
  ff <- d_fix[grepl("^(size_|singleton_)", d_fix[["quantity"]]), ]
  if (nrow(ff)) say("фокальные: ", paste(sprintf("%s R%.3f/B%.0f",
                                                 ff[["quantity"]], ff[["Rhat"]], ff[["ESS_bulk"]]), collapse = "; "))
  
  if (rep == 1L) {
    an <- anchor[anchor[["S"]] == S, ]
    for (j in seq_len(4)) {
      rj <- ch$chains[[j]]
      d_thr <- mean(rj$par[, 3]) - an[["thr"]][an[["chain"]] == j]
      d_pc  <- stats::median(rj$par[, 2]) - an[["pc_med"]][an[["chain"]] == j]
      say(sprintf("  якорь 0.5.2c цепь %d: Δthr %+.2f, Δpc %+.3f -> %s", j, d_thr, d_pc,
                  ifelse(abs(d_thr) <= 2 && abs(d_pc) <= 0.1, "OK", "РАСХОЖДЕНИЕ")))
    }
  }
  if (S == 20L && rep == 1L && requireNamespace("posterior", quietly = TRUE)) {
    n_min <- min(vapply(ch$chains, function(r) nrow(r$par), integer(1)))
    X <- do.call(cbind, lapply(ch$chains, function(r) r$par[seq_len(n_min), 3]))
    dr <- abs(conv$rhat[["threshold"]] - posterior::rhat(X))
    de <- abs(conv$ess_bulk[["threshold"]] - posterior::ess_bulk(X))
    say("spot-check posterior (threshold): Δrhat ", format(dr, digits = 3),
        ", Δess_bulk ", format(de, digits = 3), " (допуск 1e-8)")
    spot_ok <- dr <= 1e-8 && de <= 1e-8
  }
}

D <- do.call(rbind, rows)
write.csv(D, file.path(SD, "s1_convergence.csv"), row.names = FALSE)

# Итог
say("\n══ ИТОГ 2.1e ══")
say("spot-check posterior: ", ifelse(is.na(spot_ok), "не выполнен",
                                     ifelse(spot_ok, "PROЙДЕН", "НЕ ПРОЙДЕН")))
for (tag in unique(D[["fixture"]])) {
  d <- D[D[["fixture"]] == tag, ]
  nconst <- sum(d[["constant"]] & !d[["hard"]])
  fails <- d[(!is.na(d[["gate_rhat"]]) & !d[["gate_rhat"]]) |
               (!is.na(d[["gate_bulk"]]) & !d[["gate_bulk"]]) |
               (!is.na(d[["gate_tail"]]) & !d[["gate_tail"]]), ]
  hard_na <- d[d[["hard"]] & (is.na(d[["Rhat"]]) | is.na(d[["ESS_bulk"]])), ]
  say(tag, ": константных парных/фокальных ", nconst,
      "; провалов ворот ", nrow(fails),
      "; жёстких флагов ", nrow(hard_na), " -> ",
      ifelse(nrow(fails) == 0 && nrow(hard_na) == 0, "ПРОХОДИТ", "НЕ ПРОХОДИТ"))
  if (nrow(fails)) for (i in seq_len(min(10, nrow(fails))))
    say("   провал: ", fails[["quantity"]][i],
        " R=", format(fails[["Rhat"]][i]), " bulk=", format(fails[["ESS_bulk"]][i]),
        " tail=", format(fails[["ESS_tail"]][i]))
}
all_pass <- all(vapply(unique(D[["fixture"]]), function(tag) {
  d <- D[D[["fixture"]] == tag, ]
  f <- d[(!is.na(d[["gate_rhat"]]) & !d[["gate_rhat"]]) |
           (!is.na(d[["gate_bulk"]]) & !d[["gate_bulk"]]) |
           (!is.na(d[["gate_tail"]]) & !d[["gate_tail"]]), ]
  hn <- d[d[["hard"]] & (is.na(d[["Rhat"]]) | is.na(d[["ESS_bulk"]])), ]
  nrow(f) == 0 && nrow(hn) == 0
}, logical(1))) && isTRUE(spot_ok)
say("РЕШЕНИЕ: ", ifelse(all_pass, "2.1e ПРОЙДЕН", "2.1e НЕ ПРОЙДЕН — разбор по флагам выше"))
say("Время: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " мин")
say("Готово: ", format(Sys.time()))