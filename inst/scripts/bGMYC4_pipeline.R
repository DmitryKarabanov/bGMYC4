# =====================================================================
# bGMYC4 - interactive species-delimitation pipeline (Bayesian trees)
# Vector tree coloured by clade posteriors + square heatmap + k-slider
# Run with the INSTALLED package (library(bGMYC4) must work).
# Do NOT use devtools::load_all(): PSOCK workers do not see it.
# Outputs go to a folder you choose (default: bGMYC4_output).
# =====================================================================

## Interactive-only: readline() returns "" outside an interactive session,
## which would make ask_path() loop forever. Fail fast instead.
if (!interactive())
  stop("bGMYC4_pipeline.R is interactive: source() it in an interactive R session ",
       "(e.g. the RStudio console). Non-interactive use is not supported.")

suppressPackageStartupMessages({
  library(ape); library(plotly); library(bGMYC4)
})
for (p in c("treeio", "htmlwidgets", "base64enc"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Install package: ", p)

ask <- function(prompt, default) {
  v <- readline(sprintf("%s [%s]: ", prompt, default))
  if (!nzchar(trimws(v))) default else trimws(v)
}
ask_num <- function(prompt, default) {
  v <- suppressWarnings(as.numeric(ask(prompt, default)))
  if (is.na(v)) default else v
}
ask_vec <- function(prompt, default) {
  v <- suppressWarnings(as.numeric(unlist(strsplit(ask(prompt,
                                                       paste(default, collapse = ",")), "[,;[:space:]]+"))))
  v <- v[!is.na(v)]
  if (length(v) != length(default)) default else v
}
ask_yn <- function(prompt, default = "n") {
  tolower(ask(prompt, default)) == "y"
}
ask_path <- function(prompt, example) {
  repeat {
    v <- trimws(readline(sprintf("%s (e.g. %s): ", prompt, example)))
    if (nzchar(v) && file.exists(v)) return(v)
    cat("  File not found - please enter an existing file path.\n")
  }
}
call_pos <- function(f, args) do.call(f, setNames(args, names(formals(f))[seq_along(args)]))
bench_workers  <- function(tree, short_args, ladder, target_s = 3, seed = 42L) {
  ladder <- sort(unique(as.integer(ladder)), decreasing = TRUE)
  ladder <- ladder[ladder >= 1L]
  if (length(ladder) < 2L) return(ladder[1])
  w_max <- max(ladder)
  canary <- function() {
    m <- matrix(seq_len(40000) / 40000, nrow = 200)
    t0 <- proc.time()[["elapsed"]]
    for (i in 1:300) invisible(crossprod(m))
    proc.time()[["elapsed"]] - t0
  }
  c0 <- canary()
  t0 <- proc.time()[["elapsed"]]
  suppressMessages(do.call(bGMYC4::bgmyc.singlephy, c(list(phylo = tree), short_args)))
  t1 <- proc.time()[["elapsed"]] - t0
  cat(sprintf("  calibration: one short chain %.2f s\n", t1))
  n_jobs <- min(w_max * max(1L, ceiling(target_s / max(t1, 0.05))), 4L * w_max)
  cat(sprintf("  workload: %d trees per arm\n", n_jobs))
  mp <- rep(list(tree), n_jobs); class(mp) <- "multiPhylo"
  arm <- function(w) {
    gc(verbose = FALSE)
    t0 <- proc.time()[["elapsed"]]
    suppressMessages(do.call(bGMYC4::bgmyc.multiphylo,
            c(list(multiphylo = mp), short_args, list(cores = w, seed = seed))))
    proc.time()[["elapsed"]] - t0
  }
  invisible(arm(w_max))
  res <- matrix(NA_real_, nrow = 2L, ncol = length(ladder),
                dimnames = list(NULL, as.character(ladder)))
  for (r in 1:2) {
    ord <- if (r == 1L) seq_along(ladder) else rev(seq_along(ladder))
    for (j in ord) res[r, j] <- arm(ladder[j])
  }
  c1 <- canary()
  cat(sprintf("  canary: %.3f s -> %.3f s (ratio %.2f)\n", c0, c1, c1 / c0))
  mt <- colMeans(res)
  cat("  workers   pass1_s   pass2_s   mean_s   speedup\n")
  for (j in seq_along(ladder))
    cat(sprintf("  %7d  %8.2f  %8.2f  %7.2f  %7.2fx\n",
                ladder[j], res[1, j], res[2, j], mt[j], max(mt) / mt[j]))
  if (min(mt) < 2)
    cat("  WARNING: fastest arm < 2 s; Windows timer resolution makes this unreliable.\n")
  if (c1 / c0 > 1.5 || c0 / c1 > 1.5)
    cat(sprintf("  WARNING: canary drift %.2fx - machine was not quiet.\n", c1 / c0))
  cat("  Note: cluster startup is included; it amortises over larger pools.\n")
  best <- ladder[which.min(mt)]
  cat(sprintf("  recommendation: %d workers\n", best))
  best
}
diag_panel <- function(res) {
  pm <- res$par; it <- seq_len(nrow(pm))
  acc <- as.numeric(res$accept)[1:3]
  ess <- as.numeric(summary(res)$ESS)
  lab <- c("py", "pc", "t", "logpost")
  tr <- lapply(1:4, function(j) {
    f <- plotly::plot_ly(x = it, y = pm[, j], type = "scatter", mode = "lines",
                         line = list(width = 1, color = "#4C78A8"),
                         hovertemplate = paste0(lab[j], ": %{y:.4g}<extra></extra>"))
    if (j == 3) f <- f %>% plotly::add_lines(x = it, y = cumsum(pm[, j]) / it,
                         line = list(width = 2, color = "#E45756"),
                         hovertemplate = "running mean: %{y:.3g}<extra></extra>")
    f %>% plotly::layout(xaxis = list(title = "iteration"),
                         yaxis = list(title = lab[j]), showlegend = FALSE)
  })
  hi <- lapply(1:3, function(j) {
    plotly::plot_ly(x = pm[, j], type = "histogram", marker = list(color = "#54A24B"),
                    hovertemplate = paste0(lab[j], ": %{x:.4g}<br>count: %{y}<extra></extra>")) %>%
      plotly::layout(xaxis = list(title = lab[j]), yaxis = list(title = "count"),
                     showlegend = FALSE)
  })
  ab <- plotly::plot_ly(x = c("py", "pc", "th"), y = acc, type = "bar",
                        marker = list(color = "#F58518"),
                        hovertemplate = "%{x}: %{y:.3f}<extra></extra>") %>%
    plotly::layout(yaxis = list(title = "acceptance", range = c(0, 1)),
                   xaxis = list(title = ""), showlegend = FALSE)
  ttl <- sprintf("acceptance py/pc/th: %.3f / %.3f / %.3f   |   ESS bulk: %s",
                 acc[1], acc[2], acc[3], paste(round(ess), collapse = " / "))
  plotly::subplot(c(tr, hi, list(ab)), nrows = 2, shareX = FALSE, shareY = FALSE,
                  titleX = TRUE, titleY = TRUE, margin = 0.05) %>%
    plotly::layout(title = list(text = ttl, x = 0.5, font = list(size = 13)),
                   plot_bgcolor = "white", margin = list(t = 80))
}

# ---- descendant tips (self-contained copy of the package traversal) ----
desc_tips <- function(tr) {
  n <- length(tr$tip.label)
  kids <- split(tr$edge[, 2], tr$edge[, 1])
  out <- vector("list", tr$Nnode)
  get <- function(v) {
    if (!is.null(out[[v]])) return(out[[v]])
    ch <- kids[[as.character(n + v)]]
    if (is.null(ch)) ch <- integer(0)
    res <- c(ch[ch <= n], unlist(lapply(ch[ch > n] - n, get)))
    out[[v]] <<- res
    res
  }
  for (v in seq_len(tr$Nnode)) get(v)
  out
}

# ---- map BEAST2 clade posteriors onto the analysis tree ----------------
# Matching by restricted clade membership; among nodes sharing a restricted
# clade the MRCA wins (smallest total descendant count). Robust to outgroup
# pruning, haplotype collapse and node renumbering.
map_posterior <- function(tb, target) {
  tr_b <- tb@phylo; dat <- tb@data
  if (!"posterior" %in% names(dat)) {
    message("No 'posterior' annotation; tree will be drawn in grey.")
    return(rep(NA_real_, target$Nnode))
  }
  nb <- length(tr_b$tip.label)
  nid <- suppressWarnings(as.integer(as.character(dat$node)))   # character in treeio
  pval <- suppressWarnings(as.numeric(as.character(dat$posterior)))
  if (anyNA(nid)) stop("Non-integer node ids in BEAST annotations.")
  pp <- rep(NA_real_, tr_b$Nnode)
  ii <- nid > nb
  pp[nid[ii] - nb] <- pval[ii]
  
  keep <- target$tip.label
  db <- desc_tips(tr_b)
  n_all <- vapply(db, length, integer(1))
  keys <- vapply(db, function(ix) {
    l <- tr_b$tip.label[ix]; l <- l[l %in% keep]
    if (!length(l)) "" else paste(sort(l), collapse = "\r")
  }, character(1))
  ok <- nzchar(keys)
  o <- order(n_all[ok])
  kb <- keys[ok][o]; pb <- pp[ok][o]
  first <- !duplicated(kb)
  
  dt <- desc_tips(target)
  kt <- vapply(dt, function(ix) paste(sort(target$tip.label[ix]), collapse = "\r"),
               character(1))
  idx <- match(kt, kb[first])
  out <- pb[first][idx]
  cat(sprintf("  posterior mapping: matched %d of %d nodes (unmatched %d)\n",
              sum(!is.na(idx)), target$Nnode, sum(is.na(idx))))
  out
}

prune_by_patterns <- function(tr, patterns, quiet = FALSE) {
  if (!length(patterns)) return(tr)
  hit <- unique(unlist(lapply(patterns, function(p)
    tr$tip.label[grepl(p, tr$tip.label, ignore.case = TRUE)])))
  if (!length(hit)) {
    if (!quiet) message("  no taxa matched the outgroup patterns")
    return(tr)
  }
  if (!quiet) cat(sprintf("  removing %d outgroup taxa\n", length(hit)))
  ape::drop.tip(tr, hit)
}

neg_report <- function(tr, label) {
  k <- sum(tr$edge.length < 0)
  cat(sprintf("  %s: %d tips, %d nodes, negative edges %d (min %.6g)\n",
              label, length(tr$tip.label), tr$Nnode, k, min(tr$edge.length)))
  invisible(k)
}

# =====================================================================
cat("\n=== bGMYC4 interactive species-delimitation pipeline ===\n")
cat("We work with a Bayesian posterior sample of time-calibrated (ultrametric)\n")
cat("trees, e.g. from BEAST / BEAST2. You can analyse:\n")
cat("a single summary tree (MCC / consensus) only, or\n")
cat("a summary tree + a posterior sample of trees, pooling over\n")
cat("phylogenetic uncertainty (recommended).\n\n")
cat(sprintf("Working directory: %s\n", getwd()))
OUT <- trimws(readline("Output folder [bGMYC4_output] (e.g. C:/data/bGMYC4_output): "))
if (!nzchar(OUT)) OUT <- "bGMYC4_output"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cat(sprintf("  outputs will be written to: %s\n", normalizePath(OUT)))
seed_str <- trimws(readline("Random seed [] (Enter = auto-generate, or an integer): "))
par_seed <- suppressWarnings(as.integer(seed_str))
if (!nzchar(seed_str) || is.na(par_seed)) {
  par_seed <- sample.int(.Machine$integer.max, 1)
  cat(sprintf("  seed: %d (auto-generated; saved to run_report.txt)\n", par_seed))
} else {
  cat(sprintf("  seed: %d\n", par_seed))
}
cat("\n--- analysis mode ---\n")
cat("  1 = single tree only (no phylogenetic uncertainty)\n")
cat("  2 = MCC + posterior pool (propagates uncertainty)\n")
mode_choice <- as.integer(ask("Mode (1 or 2)", "1"))
if (is.na(mode_choice) || !mode_choice %in% c(1L, 2L)) mode_choice <- 1L
cat(sprintf("  mode chosen: %d\n", mode_choice))
mcc_path <- ask_path("Path to the summary (MCC / consensus) tree file", "C:/data/example.tree")
trees_path <- NULL
if (!file.exists(mcc_path)) stop("MCC tree not found: ", mcc_path)

tb <- treeio::read.beast(mcc_path)
tree <- tb@phylo
neg_report(tree, "MCC (raw)")

pool_raw <- NULL
if (mode_choice == 2L) {
  trees_path <- ask_path("Path to the posterior trees file", "C:/data/example.trees")
  if (!file.exists(trees_path)) stop("Posterior trees file not found: ", trees_path)
  pool_raw <- ape::read.nexus(trees_path)
  class(pool_raw) <- "multiPhylo"
  cat(sprintf("  posterior sample: %d trees\n", length(pool_raw)))
} else {
  cat("  single-tree mode: posterior pool skipped.\n")
}

# ---- outgroups -------------------------------------------------------
og <- ask("Outgroup name patterns, comma separated (e.g. Bosminopsis or empty to skip)", "")
og <- trimws(unlist(strsplit(og, "[,;]+"))); og <- og[nzchar(og)]
tree <- prune_by_patterns(tree, og)
if (!is.null(pool_raw)) {
  pool_raw <- lapply(pool_raw, prune_by_patterns, patterns = og, quiet = TRUE)
  class(pool_raw) <- "multiPhylo"
  cat(sprintf("  outgroups removed from %d posterior trees\n", length(pool_raw)))
}

# ---- haplotype collapse (optional: merge identical sequences) --------
hap_map <- NULL
cat("  Note: merging identical sequences changes the coalescent signal substantially;\n")
cat("  results are lineage (mOTU) delimitations, expanded back to individuals later.\n")
if (ask_yn("Collapse duplicate individuals to haplotypes? (y/n)", "n")) {
  src <- tolower(ask("Map source: FASTA alignment (f) or existing map CSV (c)?", "f"))
  if (!src %in% c("f", "c")) src <- "f"
  if (src == "c") {
    map_path <- ask_path("Haplotype map CSV (format: see ?bgmyc.collapse)", "C:/data/haplotypes.csv")
    hap_map <- utils::read.csv(map_path, stringsAsFactors = FALSE)
    labs <- tree$tip.label
    in_map <- unique(unlist(lapply(hap_map, as.character), use.names = FALSE))
    miss <- setdiff(labs, in_map)
    if (length(miss)) {
      cat(sprintf("  Map does not mention %d of %d tree tips.\n", length(miss), length(labs)))
      cat("  e.g.: ", paste(head(miss, 5), collapse = ", "), "\n", sep = "")
      cat("  Usual cause: outgroup taxa were not pruned before collapse.\n")
      stop("Haplotype map does not cover the analysis tree.")
    }
  } else {
    fasta_path <- ask_path("Aligned FASTA used to build the trees", "C:/data/alignment.fasta")
    hap_map <- bGMYC4::bgmyc.hapmap(fasta_path, tree)
    cat(sprintf("  alignment: %d individuals -> %d distinct haplotypes\n",
                length(hap_map), length(unique(hap_map))))
    write.csv(data.frame(individual = names(hap_map), representative = unname(hap_map)),
              file.path(OUT, "haplotype_map_generated.csv"), row.names = FALSE)
  }
  n0 <- length(tree$tip.label)
  cc <- call_pos(bGMYC4::bgmyc.collapse, list(tree, hap_map))
  tree <- cc$tree
  stopifnot(inherits(tree, "phylo"), length(tree$tip.label) <= n0)
  cat(sprintf("  collapsed: %d -> %d tips\n", n0, length(tree$tip.label)))
  if (!is.null(pool_raw)) {
    pool_raw <- lapply(pool_raw, function(t)
      call_pos(bGMYC4::bgmyc.collapse, list(t, hap_map))$tree)
    class(pool_raw) <- "multiPhylo"
  }
}

# ---- ultrametricity diagnostic -------------------------------------
{
  tmp <- tree
  tmp$edge.length[tmp$edge.length < 0] <- 0
  depths <- ape::node.depth.edgelength(tmp)
  tip_depths <- depths[seq_len(length(tmp$tip.label))]
  spread <- max(tip_depths) - min(tip_depths)
  rel <- spread / max(tip_depths)
  n_neg <- sum(tree$edge.length < 0)
  if (ape::is.ultrametric(tree)) {
    cat("  ultrametricity: ultrametric (root-to-tip distances equal)\n")
  } else {
    cat(sprintf("  ultrametricity: NOT strictly ultrametric (negative edges %d; root-to-tip spread %.4g = %.2e of height)\n",
                n_neg, spread, rel))
    cat("    bGMYC assumes a time-calibrated tree; fix_ultrametric repairs only small\n")
    cat("    rounding-level deviations. If this is an undated ML tree (e.g. IQ-TREE),\n")
    cat("    consider dating it (BEAST, treePL, r8s/LSD) before delimitation.\n")
  }
}
do_fix <- ask_yn("Apply fix_ultrametric? (only for small rounding-level deviations) (y/n)", "n")
if (do_fix) tree <- bGMYC4::fix_ultrametric(tree)
neg_report(tree, "analysis tree")
if (!is.null(pool_raw)) {
  if (do_fix) pool_raw <- lapply(pool_raw, bGMYC4::fix_ultrametric)
  class(pool_raw) <- "multiPhylo"
}

# ---- mode ------------------------------------------------------------
mode <- if (is.null(pool_raw)) 1L else mode_choice
n_sample <- 0L; trees_sample <- NULL
if (mode == 2L) {
  burn <- floor(length(pool_raw) * 0.10)
  n_sample <- as.integer(ask(sprintf("Trees to sample (available %d)",
                                     length(pool_raw) - burn), "100"))
  n_sample <- min(n_sample, length(pool_raw) - burn)
  set.seed(par_seed)
  trees_sample <- pool_raw[sample((burn + 1):length(pool_raw), n_sample)]
  class(trees_sample) <- "multiPhylo"
  cat(sprintf("  sampled %d trees after 10%% burn-in\n", n_sample))
}

# ---- parameters ------------------------------------------------------
ntip <- length(tree$tip.label)
sc_def <- c(20, 10, 5)   # generic package default; auto-tune below adapts it

cat("\n--- parameters (Enter accepts the default) ---\n")
par_mcmc  <- ask_num("mcmc", 100000)
par_burn  <- ask_num("burnin", 20000)
par_thin  <- ask_num("thinning", 50)
par_py1   <- ask_num("py1", 0);   par_py2 <- ask_num("py2", 1.5)
par_pc1   <- ask_num("pc1", 0);   par_pc2 <- ask_num("pc2", 2)
par_t1    <- ask_num("t1", 2)

# ---- optional auto-tuning of proposal scale --------------------------
if (ask_yn("Auto-tune proposal scale? (y/n, 10 short chains, ~2 min)", "y")) {
  tune_scale  <- sc_def
  tune_target <- c(0.30, 0.30, 0.35)
  cat("\n--- auto-tuning scale (target acceptance 0.30 / 0.30 / 0.35) ---\n")
  for (tune_r in 1:10) {
    set.seed(par_seed + tune_r)
    tune_res <- bGMYC4::bgmyc.singlephy(
      phylo = tree, mcmc = 10000, burnin = 2000, thinning = 20,
      py1 = par_py1, py2 = par_py2, pc1 = par_pc1, pc2 = par_pc2,
      t1 = par_t1, t2 = NULL, scale = tune_scale, start = NULL)
    tune_acc <- as.numeric(tune_res$accept)[1:3]
    cat(sprintf("  round %d: accept %.3f / %.3f / %.3f  |  scale %s\n",
                tune_r, tune_acc[1], tune_acc[2], tune_acc[3],
                paste(format(round(tune_scale, 4), trim = TRUE), collapse = " / ")))
    # safety: limit per-round scale change to a factor of 2
    # py/pc: scale is a precision -> raise it when acceptance is low (narrower move)
    # t: scale is a step width -> lower it when acceptance is low (narrower move)
    fac12 <- sqrt(tune_target[1:2] / pmax(tune_acc[1:2], 0.05))
    tune_scale[1:2] <- tune_scale[1:2] * pmin(pmax(fac12, 0.5), 2.0)
    fac3 <- sqrt(pmax(tune_acc[3], 0.05) / tune_target[3])
    tune_scale[3] <- tune_scale[3] * min(max(fac3, 0.5), 2.0)
    tune_scale[3] <- max(1, round(tune_scale[3]))
  }
  sc_def <- tune_scale
  sc_def[1:2] <- round(sc_def[1:2], 4)   # display precision; 0.0001 change is ~0.005% acceptance
  cat(sprintf("  tuned scale: %s  <- now the default below\n",
              paste(format(round(sc_def, 4), trim = TRUE), collapse = " / ")))
}
par_scale <- ask_vec("scale (py,pc,t)", sc_def)
n_log  <- parallel::detectCores()
n_phys <- parallel::detectCores(logical = FALSE)
if (is.na(n_log)  || n_log  < 1L) n_log  <- 1L
if (is.na(n_phys) || n_phys < 1L) n_phys <- n_log
cat(sprintf("  CPU: %d logical / %d physical cores\n", n_log, n_phys))
cat(sprintf("  Recommendation: at most %d workers (leave one logical core for the OS)\n",
            max(1L, n_log - 1L)))
cores_def <- max(1L, min(16L, n_log - 1L))
if (ask_yn("Benchmark worker counts first? (y/n, adds about 1-2 min)", "n")) {
  short_args <- list(mcmc = 10000, burnin = 2000, thinning = 25,
                     py1 = par_py1, py2 = par_py2, pc1 = par_pc1, pc2 = par_pc2,
                     t1 = par_t1, t2 = NULL, scale = par_scale, start = NULL)
  ladder <- unique(pmax(1L, as.integer(round(n_log / c(1, 2, 4)))))
  cat(sprintf("  benchmark ladder: %s\n", paste(ladder, collapse = " / ")))
  cores_def  <- bench_workers(tree, short_args, ladder, seed = par_seed)
}
cores <- as.integer(ask(sprintf("workers (total logical %d, recommend <= %d)",
                                n_log, max(1L, n_log - 1L)), cores_def))
if (is.na(cores) || cores < 1L) cores <- cores_def
if (cores > n_log) {
  cat(sprintf("  capping workers at %d (logical core count)\n", n_log))
  cores <- n_log
}
if (cores > n_log - 1L)
  cat("  Note: using all logical cores may make the system less responsive.\n")
cat(sprintf("  workers: %d\n", cores))
# ---- memory pre-flight ----
{
  est_mb <- 3e-6 * as.numeric(ntip)^3
  cat(sprintf("  memory estimate: dataprep ~ %.0f MB for %d tips (order-of-magnitude)\n",
              est_mb, ntip))
  if (!is.null(pool_raw))
    cat(sprintf("  note: pool mode holds up to ~ %.0f MB per worker (%d workers)\n",
                est_mb, cores))
  if (est_mb > 16000) {
    cat("  WARNING: large tree - expect several GB of RAM.\n")
    cat("           consider collapsing haplotypes / fewer tips / more RAM.\n")
    if (!ask_yn("Continue anyway? (y/n)", "n")) stop("Stopped by user at memory pre-flight.")
  }
}
cat(sprintf("  retained samples per chain: %d\n",
            floor((par_mcmc - par_burn) / par_thin)))

run_args <- list(mcmc = par_mcmc, burnin = par_burn, thinning = par_thin,
                 py1 = par_py1, py2 = par_py2, pc1 = par_pc1, pc2 = par_pc2,
                 t1 = par_t1, t2 = NULL, scale = par_scale, start = NULL)

# ---- single-tree run -------------------------------------------------
repeat {
  cat("\n--- single-tree run on the MCC tree ---\n")
  set.seed(par_seed)
  res_single <- do.call(bGMYC4::bgmyc.singlephy, c(list(phylo = tree), run_args))
  acc <- as.numeric(res_single$accept)[1:3]
  ess <- as.numeric(summary(res_single)$ESS)
  cat(sprintf("  acceptance py/pc/th: %.3f %.3f %.3f\n", acc[1], acc[2], acc[3]))
  cat(sprintf("  ESS bulk: %s\n", paste(round(ess), collapse = " / ")))
  print(diag_panel(res_single))
  cat("  Inspect traces and histograms in the Viewer pane.\n")
  par_names <- c("py", "pc", "th")
  for (i in seq_along(acc)) {
    low_hint  <- if (i < 3L) "increase" else "decrease"
    high_hint <- if (i < 3L) "decrease" else "increase"
    if (acc[i] < 0.15)
      cat(sprintf("  Hint: %s acceptance is LOW (%.3f) -> %s scale[%d] (now %.4g), or re-run auto-tune.\n",
                  par_names[i], acc[i], low_hint, i, par_scale[i]))
    if (acc[i] > 0.50)
      cat(sprintf("  Hint: %s acceptance is HIGH (%.3f) -> %s scale[%d] (now %.4g), or re-run auto-tune.\n",
                  par_names[i], acc[i], high_hint, i, par_scale[i]))
  }
  if (any(ess < 400))  cat("  Hint: ESS < 400 -> increase mcmc or reduce thinning.\n")
  cat(sprintf("  posterior medians: py %.3f | pc %.3f | threshold %d\n",
              median(res_single$par[, 1]), median(res_single$par[, 2]),
              round(median(res_single$par[, 3]))))
  tt <- res_single$par[, 3]
  cat(sprintf("  threshold posterior: median %d, 95%% CI [%d, %d]\n",
              round(median(tt)), round(as.numeric(quantile(tt, 0.025))),
              round(as.numeric(quantile(tt, 0.975)))))
  if (round(median(tt)) <= par_t1 + 1)
    cat("  Note: threshold median is at the lower prior bound (t1). If unexpected, reconsider t1 or scale.\n")
  choice <- tolower(ask("Proceed to convergence and pool? (y) / adjust parameters (n) / quit (q)", "y"))
  if (choice == "q") stop("Stopped by user.")
  if (choice != "n") break
  cat("\n--- adjust parameters (Enter keeps the current value) ---\n")
  par_mcmc  <- ask_num("mcmc", par_mcmc)
  par_burn  <- ask_num("burnin", par_burn)
  par_thin  <- ask_num("thinning", par_thin)
  par_py1   <- ask_num("py1", par_py1); par_py2 <- ask_num("py2", par_py2)
  par_pc1   <- ask_num("pc1", par_pc1); par_pc2 <- ask_num("pc2", par_pc2)
  par_t1    <- ask_num("t1", par_t1)
  par_scale <- ask_vec("scale (py,pc,t)", par_scale)
  run_args <- list(mcmc = par_mcmc, burnin = par_burn, thinning = par_thin,
                   py1 = par_py1, py2 = par_py2, pc1 = par_pc1, pc2 = par_pc2,
                   t1 = par_t1, t2 = NULL, scale = par_scale, start = NULL)
  cat(sprintf("  new parameters accepted: mcmc %g | burnin %g | thinning %g | py [%g, %g] | pc [%g, %g] | t1 %g | scale %s\n",
              par_mcmc, par_burn, par_thin, par_py1, par_py2, par_pc1, par_pc2, par_t1,
              paste(format(round(par_scale, 4), trim = TRUE), collapse = " / ")))
  cat(sprintf("  retained samples per chain: %d\n",
              floor((par_mcmc - par_burn) / par_thin)))
}

# ---- convergence: 4 independent chains -------------------------------
cat("\n--- convergence (4 chains, dispersed starts) ---\n")
ch <- do.call(bGMYC4::bgmyc.chains,
              c(list(phylo = tree), run_args,
                list(nchains = 4L, seed = par_seed,
                     cores = min(4L, cores), dispersed = TRUE)))
conv <- bGMYC4::bgmyc.convergence(ch)
print(round(conv$rhat, 4))
print(round(conv$ess_bulk, 0))
gate_rhat <- all(is.finite(conv$rhat)) && all(conv$rhat < 1.01)
gate_bulk <- all(is.finite(conv$ess_bulk)) && all(conv$ess_bulk >= 400)
gate_tail <- all(is.finite(conv$ess_tail[c("py", "pc")])) && all(conv$ess_tail[c("py", "pc")] >= 400)
gate_ess  <- gate_bulk && gate_tail
cat(sprintf("  Rhat < 1.01: %s | ESS bulk >= 400: %s | ESS tail(py,pc) >= 400: %s\n", gate_rhat, gate_bulk, gate_tail))
if (!gate_rhat || !gate_ess)
  message("  convergence gates not met: lengthen the chain or retune 'scale'")

# ---- pool run --------------------------------------------------------
if (mode == 2L) {
  cat(sprintf("\n--- pool run (%d trees, %d workers) ---\n", n_sample, cores))
  final_res <- do.call(bGMYC4::bgmyc.multiphylo,
                       c(list(multiphylo = trees_sample), run_args,
                         list(cores = cores, seed = par_seed)))
  ref_tree <- final_res[[1]]$tree
  post_layer <- sprintf("pool of %d trees", n_sample)
  ess_th <- vapply(final_res, function(r) {
    e <- tryCatch(as.numeric(summary(r)$ESS[3]), error = function(e) NA_real_)
    if (length(e) == 1L && is.finite(e)) e else NA_real_
  }, numeric(1))
  cat(sprintf("  per-tree ESS(th): min %s / median %s / max %s\n",
              round(min(ess_th, na.rm = TRUE)), round(median(ess_th, na.rm = TRUE)),
              round(max(ess_th, na.rm = TRUE))))
} else {
  ## Pooling chains of ONE tree is legitimate only once the gates pass.
  if (gate_rhat && gate_ess) {
    final_res <- list(bGMYC4::bgmyc.pool(ch)); class(final_res) <- "multibgmyc"
    post_layer <- "pooled 4 chains (convergence gates passed)"
    cat("  gates passed: the posterior layer uses the pooled 4 chains.\n")
  } else {
    final_res <- list(res_single); class(final_res) <- "multibgmyc"
    post_layer <- "single chain (convergence gates NOT met - exploratory)"
    message("  convergence gates not met: the posterior layer uses the single chain only.")
  }
  ref_tree <- res_single$tree
}

# ---- posterior layer -------------------------------------------------
cat("\n--- posterior partitions ---\n")
pm <- bGMYC4::spec.probmat(final_res)
p  <- bGMYC4::bgmyc.partitions(final_res)
m  <- bGMYC4::bgmyc.median(p, cores = min(cores, 8L))
b  <- bGMYC4::bgmyc.ball(p, m)
print(p); print(m); print(b)

pp <- map_posterior(tb, ref_tree)

# ---- visualisation ---------------------------------------------------
cat("\n--- interactive figures ---\n")
f_part <- file.path(OUT, "bGMYC4_partitions.html")
bGMYC4::plot.interactive.partitions(p, m, b, tree = ref_tree, probmat = pm,
                                    node_posterior = pp, save_html = f_part)
files <- f_part
if (ask_yn("Also export a standalone heatmap HTML (matrix without block outlines)? (y/n)", "n")) {
  f_heat <- file.path(OUT, "bGMYC4_heatmap.html")
  bGMYC4::plot.interactive.probmat(pm, ref_tree, tree_mode = "vector",
                                   node_posterior = pp, save_html = f_heat)
  files <- c(files, f_heat)
}

# ---- tables ----------------------------------------------------------
cat("\n--- tables ---\n")
k_all <- apply(p$partitions, 1L, max)
prov  <- p$provenance
cnt   <- if ("count" %in% names(prov)) prov$count else rep(1, nrow(prov))

wq <- function(x, w, probs) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(pp) x[which(cw >= pp)[1L]], numeric(1))
}
qk <- wq(k_all, p$weights, c(0.025, 0.5, 0.975))

# A. one row per unique partition (mirrors the slider)
tab_part <- do.call(rbind, lapply(seq_len(p$n_unique), function(u) {
  sel <- prov$row == u
  tt  <- sort(unique(prov$threshold[sel]))
  data.frame(row = u, k = k_all[u], weight = p$weights[u],
             vi_to_median = m$vi[u], inside_ball = b$inside[u],
             n_samples = sum(cnt[sel]),
             n_thresholds = length(tt),
             thresholds = if (length(tt) == 1L) as.character(tt) else
               sprintf("%d-%d", min(tt), max(tt)),
             n_trees = length(unique(prov$tree[sel])),
             is_median = u == m$row)
}))
tab_part <- tab_part[order(tab_part$k, -tab_part$weight), ]

# B. one row per threshold: exposes t != k (clamping, nested MRCAs)
tab_thr <- do.call(rbind, lapply(sort(unique(prov$threshold)), function(t) {
  sel  <- prov$threshold == t
  rows <- unique(prov$row[sel])
  ks   <- k_all[rows]
  data.frame(threshold = t, k_min = min(ks), k_max = max(ks),
             n_partitions = length(rows), n_samples = sum(cnt[sel]),
             weight = sum(cnt[sel]) / p$n_samples,
             t_equals_k = length(ks) == 1L && ks == t)
}))

# C. one row per lineage count (tabular twin of the bottom chart)
tab_k <- do.call(rbind, lapply(sort(unique(k_all)), function(g) {
  rows <- which(k_all == g)
  w    <- sum(p$weights[rows])
  bm   <- sum(p$weights[rows][b$inside[rows]])
  rep_row <- rows[which.max(p$weights[rows])]
  data.frame(k = g, weight = w, n_partitions = length(rows),
             ball_mass = bm, ball_share = bm / w,
             rep_row = rep_row, vi_rep = m$vi[rep_row])
}))
tab_k$cum_weight <- cumsum(tab_k$weight)

write.csv(tab_part, file.path(OUT, "partitions_by_row.csv"), row.names = FALSE)
write.csv(tab_thr,  file.path(OUT, "thresholds.csv"),        row.names = FALSE)
write.csv(tab_k,    file.path(OUT, "lineages.csv"),          row.names = FALSE)
files <- c(files, file.path(OUT, c("partitions_by_row.csv", "thresholds.csv", "lineages.csv")))

# membership at the weighted k quantiles (representative partition per k)
mk_part <- function(u) { v <- p$partitions[u, ]; names(v) <- p$tips; v }
mem <- do.call(rbind, lapply(seq_along(qk), function(i) {
  rows <- which(k_all == qk[i])
  v <- mk_part(rows[which.max(p$weights[rows])])
  if (!is.null(hap_map)) v <- call_pos(bGMYC4::bgmyc.expand, list(v, hap_map))
  data.frame(quantile = c("2.5%", "50%", "97.5%")[i], k = qk[i],
             tip = names(v), cluster = as.integer(v), row.names = NULL)
}))
write.csv(mem, file.path(OUT, "membership_quantiles.csv"), row.names = FALSE)
files <- c(files, file.path(OUT, "membership_quantiles.csv"))

# ---- export ----------------------------------------------------------
med_part <- m$partition
if (!is.null(hap_map))
  med_part <- call_pos(bGMYC4::bgmyc.expand, list(med_part, hap_map))
bGMYC4::bgmyc.export(med_part, file.path(OUT, "median_partition.csv"))
files <- c(files, file.path(OUT, "median_partition.csv"))

# package's own threshold profile, if present
tt_pkg <- final_res[[1]]$threshold_table
if (!is.null(tt_pkg)) {
  write.csv(tt_pkg, file.path(OUT, "threshold_table_pkg.csv"), row.names = FALSE)
  files <- c(files, file.path(OUT, "threshold_table_pkg.csv"))
}

# ---- user-selected partition (optional) -----------------------------
k_user <- suppressWarnings(as.integer(ask("Export a partition at lineage count k (Enter to skip)", "")))
if (!is.na(k_user) && k_user >= 2L) {
  rows_k <- which(k_all == k_user)
  if (!length(rows_k)) {
    cat(sprintf("  no unique partition with k = %d (available: %s)\n",
                k_user, paste(sort(unique(k_all)), collapse = ", ")))
  } else {
    if (length(rows_k) == 1L) {
      rep_row <- rows_k
    } else {
      cat(sprintf("  k = %d: %d unique partitions:\n", k_user, length(rows_k)))
      for (rr in rows_k)
        cat(sprintf("    row %d: weight %.4f, VI to median %.4f\n",
                    rr, p$weights[rr], m$vi[rr]))
      rep_row <- suppressWarnings(as.integer(ask(
        sprintf("Row to export (Enter = highest weight, row %d)",
                rows_k[which.max(p$weights[rows_k])]),
        rows_k[which.max(p$weights[rows_k])])))
      if (is.na(rep_row) || !rep_row %in% rows_k)
        rep_row <- rows_k[which.max(p$weights[rows_k])]
    }
    cat(sprintf("  exporting row %d (k = %d, weight %.4f)\n",
                rep_row, k_user, p$weights[rep_row]))
    part <- p$partitions[rep_row, ]
    names(part) <- p$tips
    if (!is.null(hap_map)) part <- call_pos(bGMYC4::bgmyc.expand, list(part, hap_map))
    bGMYC4::bgmyc.export(part, file.path(OUT, "user_partition.csv"))
    files <- c(files, file.path(OUT, "user_partition.csv"))
  }
}

saveRDS(list(result = final_res, partitions = p, median = m, ball = b,
             posterior = pp, params = run_args, convergence = conv,
             tables = list(partitions = tab_part, thresholds = tab_thr,
                           lineages = tab_k)),
        file.path(OUT, "result.rds"))

n_neq <- sum(!tab_thr$t_equals_k)
rep <- c(sprintf("tips: %d", ntip),
         sprintf("mode: %s", if (mode == 2L) sprintf("pool %d trees", n_sample) else "MCC only"),
         sprintf("posterior layer: %s", post_layer),
         sprintf("seed: %d", par_seed),
         sprintf("unique partitions: %d", p$n_unique),
         sprintf("VI median: k = %d, weight = %.4f, expected VI = %.4f nats",
                 m$n_clusters, m$probability, m$expected_vi),
         sprintf("95%% ball: radius = %.4f nats, mass = %.4f, inside %d of %d",
                 b$radius, b$mass, b$n_inside, p$n_unique),
         sprintf("lineage range inside ball: %d - %d",
                 b$nclust_range[1], b$nclust_range[2]),
         sprintf("weighted k quantiles (2.5/50/97.5%%): %s",
                 paste(qk, collapse = " / ")),
         sprintf("thresholds sampled: %d; with t != k: %d",
                 nrow(tab_thr), n_neq),
         sprintf("gates: Rhat %s, ESS %s", gate_rhat, gate_ess))
writeLines(rep, file.path(OUT, "run_report.txt"))
cat("\n=== summary ===\n"); cat(paste(rep, collapse = "\n"), "\n")
cat("\nFiles:\n"); cat(paste(" -", files, collapse = "\n"), "\n")
cat(sprintf("\nOutputs in %s\n", normalizePath(OUT)))
