## ══ Kingman-контроль фикстуры: кроны — коалесцент с общей скоростью ══
## Отличие от sim_s1a(crown_mode="shared") РОВНО ОДНО: глубина кроны случайна.
## rcoal(n_i) * (kappa*min_spec/2) -> E[глубина] = kappa*min_spec*(1-1/n_i),
## как в shared, но масштаб общий (общая lambda_c), а глубина не фиксирована.
fmt_k <- function(x) sprintf("%.17g", x)

sim_s1k <- function(S, N = 601L, seed = NULL, sing_frac = 0.25, sigma = 1.2, kappa = 0.5) {
  if (!is.null(seed)) set.seed(seed)
  newnode <- function(t) { e <- new.env(parent = emptyenv()); e$t <- t; e$kids <- NULL; e }
  root <- newnode(0); active <- list(root); t <- 0; splits <- numeric(0)
  while (length(active) < S) {
    k <- length(active); t <- t + rexp(1, rate = k); splits <- c(splits, t)
    j <- sample.int(k, 1L); p <- active[[j]]
    a <- newnode(t); b <- newnode(t); p$kids <- list(a, b)
    active[[j]] <- a; active[[k + 1L]] <- b
  }
  H <- t + rexp(1, rate = S); min_spec <- H - max(splits)
  ns <- round(S * sing_frac); nm <- S - ns; budget <- N - ns - 2L * nm
  if (budget < 0) stop("S слишком велико для N")
  w <- rlnorm(nm, 0, sigma); q <- budget * w / sum(w)
  b0 <- floor(q); rem <- budget - sum(b0)
  if (rem > 0) { o <- order(q - b0, decreasing = TRUE)[seq_len(rem)]; b0[o] <- b0[o] + 1 }
  n <- sample(c(rep(1L, ns), 2L + as.integer(b0)))
  scale <- kappa * min_spec / 2
  sp <- 0L; truth <- character(0); ds <- numeric(S); nn <- integer(S)
  nredraw <- 0L; nforced <- 0L
  emit <- function(nd, pst) {
    if (is.null(nd$kids)) {
      sp <<- sp + 1L; i <- sp; ni <- n[i]; nn[i] <<- ni; L <- H - pst
      if (ni == 1L) {
        lab <- sprintf("sp%02d_%03d", i, 1L); truth[lab] <<- sprintf("sp%02d", i)
        ds[i] <<- 0
        return(paste0(lab, ":", fmt_k(L)))
      }
      labs <- sprintf("sp%02d_%03d", i, seq_len(ni))
      y <- ape::rcoal(ni, tip.label = labs); y$root.edge <- NULL
      dep <- max(ape::node.depth.edgelength(y)) * scale
      tries <- 0L
      while (dep > L && tries < 100L) {
        y <- ape::rcoal(ni, tip.label = labs); y$root.edge <- NULL
        dep <- max(ape::node.depth.edgelength(y)) * scale
        tries <- tries + 1L
      }
      nredraw <<- nredraw + tries
      if (dep > L) {
        sc_i <- 0.99 * L / max(ape::node.depth.edgelength(y)); nforced <<- nforced + 1L
      } else sc_i <- scale
      y$edge.length <- y$edge.length * sc_i
      dep <- max(ape::node.depth.edgelength(y)); ds[i] <<- dep
      truth[labs] <<- rep(sprintf("sp%02d", i), ni)
      paste0(sub(";$", "", ape::write.tree(y, digits = 17)), ":", fmt_k(L - dep))
    } else {
      st <- nd$kids[[1]]$t; bl <- st - pst
      kids <- paste(vapply(nd$kids, function(k) emit(k, st), character(1)), collapse = ",")
      paste0("(", kids, ")", if (bl > 0) paste0(":", fmt_k(bl)) else "")
    }
  }
  st0 <- root$kids[[1]]$t
  nwk <- paste0("(", paste(vapply(root$kids, function(k) emit(k, st0), character(1)),
                           collapse = ","), ");")
  tr <- bGMYC4::fix_ultrametric(ape::read.tree(text = nwk))
  multi <- nn > 1L; scaled <- ds[multi] / (1 - 1 / nn[multi])
  list(tree = tr, truth = truth, n = n, S = S, H = H,
       diag = list(min_spec = min_spec, max_crown = max(ds),
                   cv_scaled_depth = if (length(scaled) > 1L) sd(scaled)/mean(scaled) else NA_real_,
                   n_redraw = nredraw, n_forced = nforced,
                   min_term = min(tr$edge.length[tr$edge[, 2] <= ape::Ntip(tr)])))
}