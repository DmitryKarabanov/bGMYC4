## ══ 0.5 · S1b: коалесценция по ОСОБЯМ + разметка гаплотипов резкой ══
## Только определения. Ничего не печатает и не запускает.
## Архитектура: внутри вида строится коалесцент по ОСОБЯМ (не гаплотипам),
## кроны ~ crown_frac * ствол; гаплотипы = резка кроны на глубине
## delta_frac * d; немонофилия ~ p_nonmono (перенос последнего типса группы
## в соседнюю). Коллапс = drop.tip всех, кроме представителя гаплотипа.

suppressPackageStartupMessages({library(bGMYC4); library(ape)})

fmt <- function(x) sprintf("%.17g", x)

tip_order <- function(ph) {
  nt <- ape::Ntip(ph); kids <- split(ph$edge[, 2], ph$edge[, 1]); out <- integer(0)
  rec <- function(nd) {
    if (nd <= nt) { out <<- c(out, nd); return(invisible(NULL)) }
    for (k in kids[[as.character(nd)]]) rec(k) }
  rec(nt + 1L); out
}

emit_ph <- function(ph) {
  nt <- ape::Ntip(ph); el <- stats::setNames(ph$edge.length, ph$edge[, 2])
  kids <- split(ph$edge[, 2], ph$edge[, 1])
  Lf <- function(nd) { z <- unname(el[as.character(nd)]); if (!length(z) || is.na(z)) NA_real_ else z }
  rec <- function(nd) {
    if (nd <= nt) return(paste0(ph$tip.label[nd], ":", fmt(Lf(nd))))
    ks <- kids[[as.character(nd)]]
    paste0("(", paste(vapply(ks, rec, character(1)), collapse = ","), ")",
           if (!is.na(Lf(nd))) paste0(":", fmt(Lf(nd))) else "") }
  paste0(rec(nt + 1L), ";")
}

collapse_to_reps <- function(tr, map) {
  rp <- unique(unname(map)); dr <- setdiff(tr$tip.label, rp)
  if (length(dr)) ape::drop.tip(tr, dr) else tr
}

sim_s1b2 <- function(S, N = 601L, seed = NULL, sing_frac = 0.25, sigma = 1.2,
                     crown_frac = 0.18, delta_frac = 0.16, p_nonmono = 0.10) {
  if (!is.null(seed)) set.seed(seed)
  
  ## дерево видов (Юл) — тот же порядок RNG, что в simulate.R
  nn <- function(t) { e <- new.env(parent = emptyenv()); e$t <- t; e$kids <- NULL; e }
  root <- nn(0); active <- list(root); t <- 0
  while (length(active) < S) {
    k <- length(active); t <- t + rexp(1, rate = k)
    j <- sample.int(k, 1L); p <- active[[j]]
    a <- nn(t); b <- nn(t); p$kids <- list(a, b)
    active[[j]] <- a; active[[k + 1L]] <- b }
  Ht <- t + rexp(1, rate = S)
  
  ## обилия особей
  ns <- round(S * sing_frac); nm <- S - ns; budget <- N - ns - 2L * nm
  if (budget < 0) stop("S слишком велико для N")
  w <- rlnorm(nm, 0, sigma); q <- budget * w / sum(w)
  b0 <- floor(q); rem <- budget - sum(b0)
  if (rem > 0) { o <- order(q - b0, decreasing = TRUE)[seq_len(rem)]; b0[o] <- b0[o] + 1 }
  n <- sample(c(rep(1L, ns), 2L + as.integer(b0)))
  
  subs <- character(S); ds <- numeric(S)
  reps <- character(0); map <- character(0)
  truth_i <- character(0); truth_h <- character(0)
  dup <- numeric(0); nmono <- 0L; nmulti <- 0L
  sp <- 0L
  
  build <- function(nd, pst) {
    if (is.null(nd$kids)) {
      sp <<- sp + 1L; i <- sp; ni <- n[i]; L <- Ht - pst; sid <- sprintf("sp%02d", i)
      if (ni == 1L) {
        lab <- paste0(sid, "_h001_i01")
        subs[i] <<- lab; ds[i] <<- 0
        reps <<- c(reps, lab); map <<- c(map, stats::setNames(lab, lab))
        truth_i <<- c(truth_i, sid); truth_h <<- c(truth_h, sid)
        return(invisible(NULL)) }
      ## крона вида: коалесцент по ОСОБЯМ, глубина = crown_frac * ствол
      d <- crown_frac * L; ds[i] <<- d
      cr <- ape::rcoal(ni); cr$root.edge <- NULL
      cr$edge.length <- cr$edge.length * (d / max(ape::node.depth.edgelength(cr)))
      nt <- ni; e <- cr$edge
      par <- integer(nt + cr$Nnode)
      for (k in seq_len(nrow(e))) par[e[k, 2]] <- e[k, 1]
      age <- d - ape::node.depth.edgelength(cr)
      delta <- delta_frac * d
      ## резка: каждая особь поднимается до первого предка с возрастом >= delta
      grp <- integer(nt)
      for (v in seq_len(nt)) { u <- v
      while (par[u] != 0L && age[par[u]] < delta) u <- par[u]
      grp[v] <- u }
      to <- tip_order(cr); gk <- match(grp, unique(grp))
      ## немонофилия: последний типс группы уходит в группу следующего типса
      if (p_nonmono > 0) for (g in seq_len(max(gk))) {
        pos <- which(gk[to] == g)
        if (length(pos) < 2L || runif(1) >= p_nonmono) next
        lp <- pos[length(pos)]; if (lp >= length(to)) next
        nb <- gk[to[lp + 1L]]; if (nb != g) gk[to[lp]] <- nb }
      ## потомки для проверки монофилии
      D <- vector("list", nt + cr$Nnode)
      for (v in seq_len(nt)) D[[v]] <- v
      eo <- ape::reorder.phylo(cr, "postorder")$edge
      for (k in seq_len(nrow(eo))) D[[eo[k, 1]]] <- c(D[[eo[k, 1]]], D[[eo[k, 2]]])
      anc <- function(v) { out <- v; while (par[v] != 0L) { v <- par[v]; out <- c(out, v) }; out }
      ## разметка групп гаплотипами
      for (jj in seq_along(sort(unique(gk)))) {
        g <- sort(unique(gk))[jj]; tips <- to[gk[to] == g]
        A <- anc(tips[1])
        if (length(tips) > 1L) for (v in tips[-1]) A <- intersect(A, anc(v))
        mr <- A[1]
        hid <- sprintf("%s_h%03d", sid, jj)
        labs <- sprintf("%s_i%02d", hid, seq_along(tips)); rp <- labs[1]
        cr$tip.label[tips] <- labs
        reps <<- c(reps, rp); map <<- c(map, stats::setNames(rep(rp, length(labs)), labs))
        truth_i <<- c(truth_i, rep(sid, length(labs))); truth_h <<- c(truth_h, sid)
        if (length(tips) > 1L) { nmulti <<- nmulti + 1L
        dup <<- c(dup, unname(age[mr]))
        if (setequal(D[[mr]], tips)) nmono <<- nmono + 1L } }
      subs[i] <<- sub(";$", "", emit_ph(cr))
      return(invisible(NULL)) }
    for (k in nd$kids) build(k, nd$kids[[1]]$t) }
  build(root, 0)
  
  ## сборка полного дерева по особям
  sp2 <- 0L
  rec <- function(nd, pst) {
    if (is.null(nd$kids)) { sp2 <<- sp2 + 1L; i <- sp2
    paste0(subs[i], ":", fmt(Ht - pst - ds[i])) }
    else { st <- nd$kids[[1]]$t; bl <- st - pst
    paste0("(", paste(vapply(nd$kids, function(k) rec(k, st), character(1)), collapse = ","), ")",
           if (bl > 0) paste0(":", fmt(bl)) else "") } }
  st0 <- root$kids[[1]]$t
  txt <- paste0("(", paste(vapply(root$kids, function(k) rec(k, st0), character(1)),
                           collapse = ","), ");")
  full <- ape::read.tree(text = txt)
  names(truth_i) <- names(map); names(truth_h) <- reps
  hap <- collapse_to_reps(full, map)
  aa <- sort(ape::branching.times(hap), decreasing = TRUE)
  sizes <- as.integer(table(map))
  list(full = full, hap = hap, map = map, reps = reps,
       truth_ind = truth_i, truth_hap = truth_h, height = Ht,
       diag = list(H = length(reps), dup = N - length(reps),
                   max_copies = max(sizes), sing_hap = sum(sizes == 1L),
                   dup_med_rel = median(dup)/Ht,
                   crown_max_rel = max(ds)/Ht,
                   boundary_rel = unname(aa[min(S, length(aa))])/Ht,
                   mono_frac = if (nmulti) nmono/nmulti else NA_real_))
}