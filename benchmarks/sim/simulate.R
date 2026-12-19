## ══ 0.5 · Шаг 0.5.1. Симулятор S1a: Юл + кроны коалесценции, истина в метках ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
dir.create(SD, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(bGMYC4))
suppressPackageStartupMessages(library(ape))
out <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }
fmt <- function(x) sprintf("%.17g", x)

pair_f1 <- function(a, b) {
  tb <- table(a, b)
  tp <- sum(choose(tb, 2)); pa <- sum(choose(rowSums(tb), 2)); pb <- sum(choose(colSums(tb), 2))
  if (pa == 0 || pb == 0) return(NA_real_)
  pr <- tp / pb; rc <- tp / pa
  if (pr + rc == 0) 0 else 2 * pr * rc / (pr + rc)
}
oracle_f1 <- function(tr, truth) {
  h <- stats::as.hclust(tr)
  hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs) / 2
  tv <- truth[tr$tip.label]
  best_f1 <- 0; best_cut <- NA_real_; best_k <- NA_integer_; n_tied <- 0L
  for (cut in cand) {
    cl <- stats::cutree(h, h = cut)
    f1 <- pair_f1(tv, cl)
    if (is.na(f1)) next                      # страж; на этих фикстурах недостижим
    if (f1 > best_f1) {                      # строгое >: плато не перебиваем
      best_f1 <- f1; best_cut <- cut
      best_k <- length(unique(cl)); n_tied <- 1L
    } else if (f1 == best_f1) n_tied <- n_tied + 1L
  }
  list(F1 = best_f1, cut = best_cut, k = best_k, n_tied = n_tied)
}
sim_s1a <- function(S, N = 601L, seed = NULL, crown = c(0.1, 0.3),
                    sing_frac = 0.25, sigma = 1.2,
                    crown_mode = "stem", kappa = 0.5) {
  if (!is.null(seed)) set.seed(seed)
  newnode <- function(t) { e <- new.env(parent = emptyenv()); e$t <- t; e$kids <- NULL; e }
  root <- newnode(0); active <- list(root); t <- 0; splits <- numeric(0)
  while (length(active) < S) {
    k <- length(active); t <- t + rexp(1, rate = k); splits <- c(splits, t)
    j <- sample.int(k, 1L); p <- active[[j]]
    a <- newnode(t); b <- newnode(t); p$kids <- list(a, b)
    active[[j]] <- a; active[[k + 1L]] <- b
  }
  H <- t + rexp(1, rate = S)
  min_spec <- H - max(splits)
  ns <- round(S * sing_frac); nm <- S - ns; budget <- N - ns - 2L * nm
  if (budget < 0) stop("S слишком велико для N")
  w <- rlnorm(nm, 0, sigma); q <- budget * w / sum(w)
  b0 <- floor(q); rem <- budget - sum(b0)
  if (rem > 0) { o <- order(q - b0, decreasing = TRUE)[seq_len(rem)]; b0[o] <- b0[o] + 1 }
  n <- sample(c(rep(1L, ns), 2L + as.integer(b0)))
  sp <- 0L; truth <- character(0); ds <- numeric(S); pend <- numeric(S)
  emit <- function(nd, pst) {
    if (is.null(nd$kids)) {
      sp <<- sp + 1L; i <- sp; ni <- n[i]; L <- H - pst; pend[i] <<- L
      if (ni == 1L) {
        lab <- sprintf("sp%02d_%03d", i, 1L); truth[lab] <<- sprintf("sp%02d", i)
        return(paste0(lab, ":", fmt(L)))
      }
      d <- if (crown_mode == "stem") runif(1, crown[1], crown[2]) * L
      else kappa * min_spec * (1 - 1 / ni)
      ds[i] <<- d
      labs <- sprintf("sp%02d_%03d", i, seq_len(ni))
      y <- ape::rcoal(ni, tip.label = labs); y$root.edge <- NULL
      y$edge.length <- y$edge.length * (d / max(ape::node.depth.edgelength(y)))
      truth[labs] <<- rep(sprintf("sp%02d", i), ni)
      paste0(sub(";$", "", ape::write.tree(y, digits = 17)), ":", fmt(L - d))
    } else {
      st <- nd$kids[[1]]$t; bl <- st - pst
      kids <- paste(vapply(nd$kids, function(k) emit(k, st), character(1)), collapse = ",")
      paste0("(", kids, ")", if (bl > 0) paste0(":", fmt(bl)) else "")
    }
  }
  st0 <- root$kids[[1]]$t
  nwk <- paste0("(", paste(vapply(root$kids, function(k) emit(k, st0), character(1)),
                           collapse = ","), ");")
  tr <- fix_ultrametric(ape::read.tree(text = nwk))
  min_spec <- H - max(splits)
  list(tree = tr, truth = truth, n = n, S = S, H = H,
       diag = list(max_crown = max(ds), min_spec_time = min_spec,
                   n_overlap = sum(ds > min_spec), n_singletons = sum(n == 1L),
                   max_abund = max(n), min_term = min(tr$edge.length[tr$edge[, 2] <= Ntip(tr)])))
}

rows <- list(); k <- 0
for (S in c(20L, 40L, 60L)) {
  s <- sim_s1a(S, seed = S)                 #фиксируем: S как зерно для демо
  tr <- s$tree; tv <- s$truth[tr$tip.label]
  ok <- c(n_tips = ape::Ntip(tr) == 601L,
          ultrametric = ape::is.ultrametric(tr), binary = ape::is.binary(tr),
          no_zero_tips = !any(tr$edge.length[tr$edge[, 2] <= ape::Ntip(tr)] == 0),
          labels = setequal(names(s$truth), tr$tip.label),
          dataprep = !inherits(try(bGMYC4::bgmyc.dataprep(tr), silent = TRUE), "try-error"))
  of_res <- oracle_f1(tr, s$truth)
  of <- of_res$F1
  thr_oracle <- of_res$cut
  k_oracle <- of_res$k
  n_tied_oracle <- of_res$n_tied
  k <- k + 1
  rows[[k]] <- data.frame(S = S, species_true = length(unique(tv)),
                          singletons = s$diag$n_singletons, max_abund = s$diag$max_abund,
                          max_crown = s$diag$max_crown, min_spec_time = s$diag$min_spec_time,
                          n_overlap = s$diag$n_overlap, min_term = s$diag$min_term,
                          oracle_F1 = of, thr_oracle = thr_oracle,
                          k_oracle = k_oracle, n_tied_oracle = n_tied_oracle,
                          all_checks = all(ok))
  say("── S=", S, ": ", paste(names(ok), ok, collapse = "; "))
  say("   видов ", length(unique(tv)), "; синглтонов ", s$diag$n_singletons,
      "; макс обилие ", s$diag$max_abund, "; мин терминальная ветвь ",
      format(s$diag$min_term, digits = 3))
  say("   макс крона ", round(s$diag$max_crown, 5), "; самое молодое видообразование ",
      round(s$diag$min_spec_time, 5), "; видов с перекрытием ", s$diag$n_overlap,
      "; ОРАКУЛЬНАЯ F1 = ", round(of, 4), " (thr = ", round(thr_oracle, 5),
      ", k = ", k_oracle, ", плато = ", n_tied_oracle, ")")
}
res <- do.call(rbind, rows)
write.csv(res, file.path(SD, "sim_check.csv"), row.names = FALSE)
say(paste(capture.output(print(res, row.names = FALSE, digits = 4)), collapse = "\n"))
gi <- readLines(file.path(REPO, ".gitignore"), warn = FALSE)
if (!any(gi == "benchmarks/sim/*.rds"))
  writeLines(c(gi, "benchmarks/sim/*.rds", "!benchmarks/sim/*.csv"), file.path(REPO, ".gitignore"))
writeLines(out, file.path(SD, "step05a.txt"), useBytes = TRUE)