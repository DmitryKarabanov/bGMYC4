# ══ Общие чистые функции для фикстур S1a и оракульного провенанса ══
# Без побочных эффектов. simulate.R и s23_oracle_provenance.R используют этот файл.

fmt <- function(x) sprintf("%.17g", x)

pair_f1 <- function(a, b) {
  tb <- table(a, b)
  tp <- sum(choose(tb, 2)); pa <- sum(choose(rowSums(tb), 2)); pb <- sum(choose(colSums(tb), 2))
  if (pa == 0 || pb == 0) return(NA_real_)
  pr <- tp / pb; rc <- tp / pa
  if (pr + rc == 0) 0 else 2 * pr * rc / (pr + rc)
}

# Истина из меток типсов:  "sp01_003" -> "sp01"
truth_from_labels <- function(tips) {
  sp <- sub("_\\d+$", "", tips)
  if (any(sp == tips))
    stop("метки не в формате spXX_NNN: ", paste(head(tips[sp == tips]), collapse = ", "))
  setNames(sp, tips)
}

# Оракул: максимум парной F1 по всем разрезам + полный провенанс.
# height = 2*возраст (зонд 15.12.2026), поэтому cut_age = cut_hclust/2.
oracle_f1_provenance <- function(tr, truth) {
  h  <- stats::as.hclust(tr); hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs) / 2
  tv <- truth[tr$tip.label]
  best_f1 <- 0; best_cut <- NA_real_; best_cl <- NULL; n_tied <- 0L
  for (cut in cand) {
    cl <- stats::cutree(h, h = cut)
    f1 <- pair_f1(tv, cl)
    if (is.na(f1)) next
    if (f1 > best_f1) { best_f1 <- f1; best_cut <- cut; best_cl <- cl; n_tied <- 1L }
    else if (f1 == best_f1) n_tied <- n_tied + 1L
  }
  stopifnot(identical(names(best_cl), tr$tip.label))   # страж: порядок типсов согласован
  part <- match(best_cl, unique(best_cl))               # канонические 1..k
  list(F1 = best_f1,
       cut_hclust = best_cut,
       cut_age    = best_cut / 2,
       k          = length(unique(part)),
       n_tied     = n_tied,
       partition  = setNames(part, tr$tip.label))
}

get_tree <- function(chains) {
  if (inherits(chains, "singlebgmyc")) return(chains$tree)
  if (inherits(chains, "multibgmyc"))  return(chains[[1]]$tree)
  stop("ожидался 'singlebgmyc' или 'multibgmyc'")
}

# 4 отдельные цепи -> один multibgmyc (если сохранены раздельно)
# Нормализация формата цепей. Ловушка проекта: bgmyc.chains() даёт класс
# bgmycchains, который bgmyc.partitions() не принимает — работаем со $chains.
unwrap_chains <- function(x) {
  if (inherits(x, "bgmycchains"))  return(unwrap_chains(x[["chains"]]))
  if (inherits(x, "multibgmyc"))   return(x)
  if (inherits(x, "singlebgmyc"))  return(structure(list(x), class = "multibgmyc"))
  if (is.list(x) && length(x) > 0L && all(vapply(x, inherits, logical(1), "singlebgmyc")))
    return(structure(x, class = "multibgmyc"))
  stop("неизвестный формат цепей: ", paste(class(x), collapse = "/"))
}

tree_diff <- function(a, b) {
  list(tips = identical(a$tip.label, b$tip.label),
       edge = identical(a$edge, b$edge),
       max_dlen = if (length(a$edge.length) == length(b$edge.length))
         max(abs(a$edge.length - b$edge.length)) else NA_real_)
}

# Апостериорная медиана: F1 и число линий против истины
posterior_median_f1 <- function(chains, truth) {
  p   <- bgmyc.partitions(chains)
  m   <- bgmyc.median(p)
  med <- p$partitions[m$row, ]
  tv  <- truth[p$tips]
  list(k_post = max(med), F1_post = pair_f1(tv, med),
       median_row = m$row, median_mass = p$weights[m$row], median_exact = m$exact)
}

# ── симулятор (дословно из simulate.R; при изменении обновить оба места) ──
sim_s1a <- function(S, N = 601L, seed = NULL, crown = c(0.1, 0.3),
                    sing_frac = 0.25, sigma = 1.2, crown_mode = "stem", kappa = 0.5) {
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
  list(tree = tr, truth = truth, n = n, S = S, H = H,
       diag = list(max_crown = max(ds), min_spec_time = H - max(splits),
                   n_overlap = sum(ds > (H - max(splits))), n_singletons = sum(n == 1L),
                   max_abund = max(n),
                   min_term = min(tr$edge.length[tr$edge[, 2] <= ape::Ntip(tr)])))
}