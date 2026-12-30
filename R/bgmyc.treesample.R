#' Diagnose a posterior sample of input trees
#'
#' Reports effective sample sizes (Geyer estimator) separately for tree
#' statistics, for the number of lineages at given time thresholds, and for
#' targeted pairwise conspecificity indicators; checks haplotype integrity,
#' flags negative internal branches (an MCC/TreeAnnotator annotation artefact
#' invisible to is.ultrametric()), and warns about a degenerate VI-median.
#' No MCMC is run.
#'
#' @param trees List of \code{phylo} objects (or \code{multiPhylo}) with identical
#'   tip label sets; order may differ. The first tree is the reference for pairs.
#' @param haplotypes Optional: named vector (tip label -> haplotype group), or a
#'   data.frame with columns \code{tree_label} and \code{haplotype_id}.
#' @param median Optional result of \code{bgmyc.median()}, used only for the
#'   degenerate-median warning.
#' @param thresholds Numeric time thresholds, in branch-length units.
#' @param ltt_fractions Fractions of root height for lineages-through-time.
#' @param n_pairs Target number of targeted pairs per threshold.
#' @param seed Seed for pair selection (set per threshold).
#' @param vi_threshold Expected VI above which a two-cluster median is flagged.
#' @param lnp Optional log-posterior trace; reported, never flagged.
#' @return Object of class \code{"bgmyctreesample"}.
#' @export
bgmyc.treesample <- function(trees, haplotypes = NULL, median = NULL,
                             thresholds = c(2, 5, 10, 20),
                             ltt_fractions = c(0.02, 0.05, 0.10, 0.20, 0.40),
                             n_pairs = 200L, seed = 42L,
                             vi_threshold = 0.1, lnp = NULL) {
  ## RNG state guard: restore the caller's stream exactly; a session without
  ## .Random.seed stays seedless. The removal is conditional: if the call errors
  ## before the first set.seed(), a blind rm() would warn about a missing object.
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
  }, add = TRUE)
  if (inherits(trees, "phylo")) trees <- list(trees)
  ## ape multiPhylo may keep tip labels once in attr(,"TipLabel") and leave
  ## each tree's tip.label NULL. unclass() does not restore them; downstream
  ## ape C code can then abort the R session when n = 0. Extract via [[,
  ## which restores the labels, and guard against empty tip labels.
  if (inherits(trees, "multiPhylo"))
    trees <- lapply(seq_along(trees), function(i) trees[[i]])
  if (!is.list(trees) || length(trees) < 2L)
    stop("'trees' must contain at least two phylo objects")
  if (!all(vapply(trees, function(z) inherits(z, "phylo"), logical(1))))
    stop("all elements of 'trees' must be of class 'phylo'")
  if (any(vapply(trees, function(z) is.null(z$tip.label) ||
                 length(z$tip.label) == 0L, logical(1))))
    stop("every tree must carry tip labels (compressed multiPhylo not restored?)")
  labs <- trees[[1L]]$tip.label; n <- length(labs); nt <- length(trees)
  
  if (anyDuplicated(labs)) stop("duplicate tip labels in the reference tree")
  if (!all(vapply(trees, function(z) setequal(z$tip.label, labs), logical(1))))
    stop("tip label sets differ across trees")
  n_pairs <- as.integer(n_pairs); thr <- as.numeric(thresholds)
  dep <- as.numeric(ltt_fractions)
  trip <- function(x) c(basic = .ess_basic(x), bulk = .ess_bulk(x), tail = .ess_tail(x))
  warns <- character(0)
  
  ## tree statistics (recon.R 0.6c)
  S <- t(vapply(trees, function(t) {
    bt <- ape::branching.times(t); H <- max(bt)
    kk <- split(t$edge[, 2L], t$edge[, 1L])
    ch <- sum(vapply(kk, function(k) all(k <= n), logical(1)))
    c(H, sum(t$edge.length), ch,
      vapply(dep * H, function(d) n - sum(bt <= d), numeric(1)))
  }, numeric(3L + length(dep))))
  colnames(S) <- c("root_height", "total_length", "cherries",
                   paste0("LTT_", dep * 100, "pct"))
  E <- t(vapply(seq_len(ncol(S)), function(j) trip(S[, j]), numeric(3)))
  stats <- data.frame(statistic = colnames(S), mean = colMeans(S),
                      sd = as.numeric(apply(S, 2L, stats::sd)),
                      ess_basic = E[, "basic"], ess_bulk = E[, "bulk"],
                      ess_tail = E[, "tail"],
                      constant = as.logical(apply(S, 2L, function(z) length(unique(z)) == 1L)),
                      row.names = NULL, stringsAsFactors = FALSE)
  
  ## 1.6: negative internal branches / non-monotone branching times.
  ## TreeAnnotator MCC trees annotate node heights independently, so a child may
  ## sit above its parent and the connecting branch becomes negative. Tip depths
  ## telescope to the root height, hence is.ultrametric() cannot detect this.
  eq <- t(vapply(trees, function(t) {
    nn <- length(t$tip.label); N <- nn + t$Nnode
    t <- ape::reorder.phylo(t, "cladewise")
    el <- t$edge.length
    neg <- which(el < 0 & t$edge[, 2L] > nn)
    d <- ape::node.depth.edgelength(t)
    H <- max(d[seq_len(nn)])
    ht <- H - d                       
    pa <- integer(N); pa[t$edge[, 2L]] <- t$edge[, 1L]
    inv <- 0L
    for (v in (nn + 1L):N) {
      p <- pa[v]
      if (p > nn && ht[p] < ht[v]) inv <- inv + 1L
    }
    c(n_negative = length(neg),
      min_negative = if (length(neg)) min(el[neg]) else NA_real_,
      n_inversions = inv)
  }, numeric(3)))
  
  edge_sum <- data.frame(tree = seq_len(nt),
                         n_negative = as.integer(eq[, "n_negative"]),
                         min_negative = eq[, "min_negative"],
                         n_inversions = as.integer(eq[, "n_inversions"]),
                         row.names = NULL, stringsAsFactors = FALSE)
  aff <- which(edge_sum$n_negative > 0L)
  edge_detail <- NULL
  edge_nested <- list(tree = NA_integer_, n_thresholds = 0L,
                      t_min = NA_integer_, t_max = NA_integer_)
  if (length(aff)) {
    q <- aff[1L]; tq <- trees[[q]]
    idx <- which(tq$edge.length < 0 & tq$edge[, 2L] > n)
    dq <- ape::node.depth.edgelength(tq); Hq <- max(dq[seq_len(n)])
    edge_detail <- data.frame(tree = q, parent = tq$edge[idx, 1L],
                              child = tq$edge[idx, 2L], length = tq$edge.length[idx],
                              height_parent = Hq - dq[tq$edge[idx, 1L]],
                              height_child = Hq - dq[tq$edge[idx, 2L]],
                              row.names = NULL, stringsAsFactors = FALSE)
    dp <- tryCatch(bgmyc.dataprep(tq), error = function(e) NULL)
    if (!is.null(dp)) {
      Nq <- n + tq$Nnode
      paq <- integer(Nq); paq[tq$edge[, 2L]] <- tq$edge[, 1L]
      tsq <- if (tq$Nnode >= 2L) seq.int(2L, tq$Nnode) else integer(0)
      isn <- vapply(tsq, function(k) {
        nodes <- n + dp$mrca.nodes[[k]]
        if (length(nodes) < 2L) return(FALSE)
        mark <- logical(Nq); mark[nodes] <- TRUE
        any(vapply(nodes, function(v) {
          a <- paq[v]
          while (a > 0L) { if (mark[a]) return(TRUE); a <- paq[a] }
          FALSE
        }, logical(1)))
      }, logical(1))
      edge_nested <- list(tree = q, n_thresholds = sum(isn),
                          t_min = if (any(isn)) min(tsq[isn]) else NA_integer_,
                          t_max = if (any(isn)) max(tsq[isn]) else NA_integer_)
    }
    warns <- c(warns, sprintf(
      "negative internal branches: %d of %d trees (max %d in one tree, min length %.4g); %d trees with non-monotone branching times -- likely MCC/TreeAnnotator annotation artefact, invisible to is.ultrametric(). Nested MRCA on tree %d: %d thresholds (t %s..%s).",
      length(aff), nt, max(edge_sum$n_negative),
      min(edge_sum$min_negative, na.rm = TRUE),
      sum(edge_sum$n_inversions > 0L, na.rm = TRUE),
      edge_nested$tree, edge_nested$n_thresholds, edge_nested$t_min, edge_nested$t_max))
  }
  edge_diag <- list(summary = edge_sum, detail = edge_detail, nested = edge_nested)
  
  ## cutting a tree at time th (recon.R 0.6d/0.6e)
  prep <- lapply(trees, function(t) {
    t <- ape::reorder.phylo(t, "cladewise")
    d <- ape::node.depth.edgelength(t); H <- max(d[seq_len(n)])
    list(e = t$edge, ht = H - d, nn = n + t$Nnode, root = n + 1L,
         ord = match(labs, t$tip.label))
  })
  cr_of <- function(p, th) {
    cr <- integer(p$nn); cr[p$root] <- p$root
    for (k in seq_len(nrow(p$e))) {
      v <- p$e[k, 2L]; q <- p$e[k, 1L]
      cr[v] <- if (p$ht[q] > th) v else cr[q]
    }
    cr[seq_len(n)][p$ord]
  }
  
  ## haplotype map
  hap <- tg <- multi <- NULL
  if (!is.null(haplotypes)) {
    if (is.data.frame(haplotypes)) {
      if (!all(c("tree_label", "haplotype_id") %in% names(haplotypes)))
        stop("'haplotypes' data.frame needs tree_label and haplotype_id")
      hv <- as.character(haplotypes[["haplotype_id"]])
      names(hv) <- as.character(haplotypes[["tree_label"]])
    } else {
      if (is.null(names(haplotypes))) stop("'haplotypes' must be a named vector")
      if (anyDuplicated(names(haplotypes))) stop("duplicated names in 'haplotypes'")
      hv <- as.character(haplotypes)
      names(hv) <- names(haplotypes)   # as.character() strips names
    }
    if (!all(labs %in% names(hv))) stop("'haplotypes' does not cover all tips")
    hap <- match(hv[labs], unique(hv[labs])); tg <- table(hap)
    multi <- as.integer(names(tg)[tg > 1L])
  }
  
  ## reference tree for targeted pairs (recon.R 0.6e)
  ref <- trees[[1L]]
  desc <- .tip_descendants(ref)
  if (length(desc) != ref$Nnode) stop("unexpected .tip_descendants() structure")
  d0 <- ape::node.depth.edgelength(ref); ht0 <- max(d0[seq_len(n)]) - d0
  kids0 <- split(ref$edge[, 2L], ref$edge[, 1L])
  node_ids <- (n + 1L):(n + ref$Nnode)
  nchild <- vapply(node_ids, function(v) length(kids0[[as.character(v)]]), integer(1))
  pick <- function(ch) {
    if (ch <= n) return(ch)
    dd <- desc[[ch - n]]
    if (length(dd) == 1L) return(dd)   # guard: sample() on a scalar means 1:x
    sample(dd, 1L)
  }
  
  K <- matrix(NA_real_, nt, length(thr))
  HB <- if (!is.null(hap)) matrix(NA_real_, nt, length(thr)) else NULL
  HA <- HB
  pairs <- vector("list", length(thr))
  for (j in seq_along(thr)) {
    th <- thr[j]
    CID <- lapply(prep, cr_of, th = th)
    K[, j] <- vapply(CID, function(z) length(unique(z)), numeric(1))
    if (mean(K[, j]) <= 1) warns <- c(warns, sprintf(
      "threshold %g: all tips in one cluster", th))
    if (!is.null(hap)) {
      NC <- lapply(CID, function(cid) tapply(cid, hap, function(z) length(unique(z))))
      HB[, j] <- vapply(NC, function(nc) sum(nc[as.character(multi)] > 1L), numeric(1))
      HA[, j] <- vapply(NC, function(nc)
        sum(tg[as.character(multi)][nc[as.character(multi)] > 1L]), numeric(1))
    }
    inwin <- which(ht0[node_ids] >= 0.5 * th & ht0[node_ids] <= 2 * th & nchild >= 2L)
    n_win <- length(inwin)
    set.seed(seed)
    used <- if (n_win > n_pairs) sample(inwin, n_pairs) else inwin
    n_used <- length(used); ninf <- 0L; eb <- eu <- NA_real_; emin <- emax <- NA_real_
    plo <- phi <- 0L; np <- 0L; pmin <- pmed <- pmax <- NA_real_; pr <- NULL
    if (n_used > 0L) {
      k_per <- max(1L, as.integer(ceiling(n_pairs / n_used)))
      pr <- do.call(rbind, lapply(used, function(v) {
        kk <- kids0[[as.character(n + v)]]
        do.call(rbind, lapply(seq_len(k_per), function(z) {
          two <- if (length(kk) > 2L) sample(kk, 2L) else kk[1:2]
          c(pick(two[1L]), pick(two[2L]))
        }))
      }))
      np <- nrow(pr)
      P <- matrix(NA_real_, nt, np)
      for (i in seq_len(nt)) {
        cid <- CID[[i]]
        P[i, ] <- as.numeric(cid[pr[, 1L]] == cid[pr[, 2L]])
      }
      p <- colMeans(P); plo <- sum(p < 0.05); phi <- sum(p > 0.95)
      pmin <- min(p); pmed <- stats::median(p); pmax <- max(p)
      inf <- which(p > 0.05 & p < 0.95); ninf <- length(inf)
      if (ninf > 0L) {
        EP <- t(vapply(inf, function(z) trip(P[, z]), numeric(3)))
        eb <- stats::median(EP[, "basic"]); eu <- stats::median(EP[, "bulk"])
        emin <- min(EP[, "bulk"]); emax <- max(EP[, "bulk"])
      }
      if (ninf < 20L) {
        why <- if (n_win < 20L) "few nodes in the depth window (tree structure)"
        else "all pair probabilities extreme (uncorrelated pool or too shallow threshold)"
        warns <- c(warns, sprintf(
          "threshold %g: %d informative of %d pairs (%d nodes in window; p in [%.3f, %.3f]) -- %s",
          th, ninf, np, n_win, pmin, pmax, why))
      }
    } else warns <- c(warns, sprintf(
      "threshold %g: no internal node in the [0.5x, 2x] window", th))
    pairs[[j]] <- list(threshold = th, n_nodes_window = n_win, n_nodes_used = n_used,
                       n_pairs = np, n_informative = ninf, p_low = plo, p_high = phi,
                       ess_basic_median = eb, ess_bulk_median = eu,
                       ess_bulk_min = emin, ess_bulk_max = emax,
                       p_min = pmin, p_median = pmed, p_max = pmax, pairs_ij = pr)
  }
  EK <- t(vapply(seq_len(ncol(K)), function(j) trip(K[, j]), numeric(3)))
  thr_tab <- data.frame(threshold = thr, clusters_mean = colMeans(K),
                        ess_basic = EK[, "basic"], ess_bulk = EK[, "bulk"],
                        ess_tail = EK[, "tail"],
                        constant = as.logical(apply(K, 2L, function(z) length(unique(z)) == 1L)),
                        row.names = NULL, stringsAsFactors = FALSE)
  hap_tab <- NULL
  if (!is.null(hap)) hap_tab <- data.frame(threshold = thr,
                                           n_multi = length(multi), broken_mean = colMeans(HB), affected_mean = colMeans(HA),
                                           row.names = NULL, stringsAsFactors = FALSE)
  
  lnp_tab <- NULL
  if (!is.null(lnp)) lnp_tab <- c(n = length(lnp), trip(as.numeric(lnp)))
  
  if (!is.null(median)) {
    nc <- median[["n_clusters"]]; ev <- median[["expected_vi"]]
    if (is.null(nc) || is.null(ev))
      stop("'median' must be a bgmyc.median() result (n_clusters, expected_vi)")
    if (nc <= 2L && is.finite(ev) && ev > vi_threshold) warns <- c(warns, sprintf(
      "degenerate VI-median: %d clusters at the lower prior bound with expected VI %.4f nat (> %.3f) -- likely conflicting trees",
      nc, ev, vi_threshold))
  }
  out <- list(n_trees = nt, n_tips = n, stats = stats, thresholds = thr_tab, edges = edge_diag, 
              pairs = pairs, haplotypes = hap_tab, lnp = lnp_tab,
              warnings = warns, seed = seed, n_pairs = n_pairs)
  class(out) <- "bgmyctreesample"
  if (length(warns)) warning(paste(warns, collapse = "\n"), call. = FALSE)
  out
}

#' @export
print.bgmyctreesample <- function(x, ...) {
  cat("bGMYC4 tree-sample diagnostics\n")
  cat("  trees:", x$n_trees, "  tips:", x$n_tips, "\n")
  cat("  tree statistics (ESS: basic / bulk / tail)\n")
  for (i in seq_len(nrow(x$stats))) {
    s <- x$stats[i, ]
    cat(sprintf("    %-14s %7.1f /%7.1f /%7.1f%s\n", s$statistic,
                s$ess_basic, s$ess_bulk, s$ess_tail,
                if (isTRUE(s$constant)) "  [constant]" else ""))
  }
  cat("  lineages at threshold and targeted pairs\n")
  for (j in seq_along(x$pairs)) {
    pp <- x$pairs[[j]]; tt <- x$thresholds[j, ]
    cat(sprintf("    th=%-6g clusters %6.1f  ESS %7.1f | nodes %d, pairs %d, inf %d, pair ESS %s, p [%.3f-%.3f]\n",
                tt$threshold, tt$clusters_mean, tt$ess_bulk,
                pp$n_nodes_window, pp$n_pairs, pp$n_informative,
                if (is.na(pp$ess_bulk_median)) "NA" else sprintf("%.1f", pp$ess_bulk_median),
                pp$p_min, pp$p_max))
  }
  if (!is.null(x$haplotypes)) {
    cat("  haplotype integrity (mean broken / affected)\n")
    for (i in seq_len(nrow(x$haplotypes))) {
      h <- x$haplotypes[i, ]
      cat(sprintf("    th=%-6g %.2f of %d / %.2f individuals\n",
                  h$threshold, h$broken_mean, h$n_multi, h$affected_mean))
    }
  }
  if (!is.null(x$lnp)) cat("  lnP (report only): ESS bulk", round(x$lnp[["bulk"]], 1), "\n")
  if (!is.null(x$edges)) {
    e <- x$edges
    cat("  internal edge quality\n")
    cat(sprintf("    trees with negative internal branches: %d of %d; non-monotone branching times: %d\n",
                sum(e$summary$n_negative > 0L), x$n_trees,
                sum(e$summary$n_inversions > 0L, na.rm = TRUE)))
    if (any(e$summary$n_negative > 0L)) {
      cat(sprintf("    max negative in one tree: %d; min length %.4g\n",
                  max(e$summary$n_negative), min(e$summary$min_negative, na.rm = TRUE)))
      cat(sprintf("    nested-MRCA thresholds on tree %s: %d (t %s..%s)\n",
                  e$nested$tree, e$nested$n_thresholds, e$nested$t_min, e$nested$t_max))
    }
  }
  if (length(x$warnings)) { cat("  warnings:\n")
    for (w in x$warnings) cat("    - ", w, "\n", sep = "") }
  invisible(x)
}
