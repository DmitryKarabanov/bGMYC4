#' Multiple independent MCMC chains for ONE tree
#'
#' Runs `nchains` independent chains on the same tree (optionally from
#' overdispersed starts drawn from the priors) for Gelman-Rubin diagnostics.
#'
#' @param phylo An `ape` `"phylo"` object (see [bgmyc.singlephy()]).
#' @param nchains Number of chains (>= 2).
#' @param seed Optional integer; per-chain L'Ecuyer-CMRG streams, caller RNG restored.
#' @param cores Number of parallel PSOCK workers (default 1).
#' @param dispersed Logical; draw overdispersed starting values from the priors.
#' @inheritParams bgmyc.singlephy
#' @return Object of class `"bgmycchains"`: `chains` (list of `"singlebgmyc"`),
#'   `nchains`, `dispersed`.
#' @seealso [bgmyc.convergence()], [bgmyc.pool()]
#' @examples
#' data(east10)
#' ch <- bgmyc.chains(east10[[1]], mcmc = 100, burnin = 10, thinning = 10,
#'                    nchains = 2, seed = 123)
#' bgmyc.convergence(ch)
#' @export
bgmyc.chains <- function(phylo, mcmc, burnin, thinning,
                         py1 = 0, py2 = 2, pc1 = 0, pc2 = 2,
                         t1 = 2, t2 = NULL,
                         scale = c(20, 10, 5), start = NULL,
                         sampler = bgmyc.gibbs, likelihood = bgmyc.lik_fast,
                         prior = bgmyc.prior,
                         nchains = 4L, seed = NULL, cores = 1L,
                         dispersed = TRUE) {
  # Force all arguments so the worker closure captures plain values, not lazy
  # promises. On parallel workers the caller's frame (e.g. a script-local
  # `params`) is not available, so an unforced promise like mcmc = params$mcmc
  # would fail with "object 'params' not found".
  force(phylo); force(mcmc); force(burnin); force(thinning)
  force(py1); force(py2); force(pc1); force(pc2); force(t1); force(t2)
  force(scale); force(start); force(sampler); force(likelihood); force(prior)
  force(nchains); force(seed); force(cores); force(dispersed)

  nchains <- as.integer(nchains)
  if (nchains < 2L) stop("nchains must be >= 2 (Gelman-Rubin needs >= 2 chains).")
  cores <- .validate_cores(cores)
  if (is.null(seed))
    message("NOTE: seed = NULL -> chains are not reproducible.")

  dat <- bgmyc.dataprep(phylo)
  ## Shared table cache for chains of one tree. When cores = 1, chains run
  ## sequentially and reuse tables; when cores > 1, each worker gets
  ## its own copy during serialization — no race conditions, separate construction (standard).
  dat$.fastcache <- new.env(parent = emptyenv())
  NNodes <- dat$tree$Nnode
  if (is.null(t2))    t2 <- NNodes
  if (is.null(start)) start <- c(max(1e-3, (py1 + py2) / 2),
                                 max(1e-3, (pc1 + pc2) / 2),
                                 round(max(2, (max(2, t1) + min(t2, NNodes)) / 2)))
  th_lo <- max(2, t1); th_hi <- min(t2, NNodes)
  if (th_lo > th_hi) stop("Empty threshold range after clamping to [2, Nnode].")

  ## per-chain RNG streams (same scheme as bgmyc.multiphylo)
  seeds <- NULL
  if (!is.null(seed)) {
    oldkind <- RNGkind()
    oldseed <- if (exists(".Random.seed", envir = .GlobalEnv))
                 get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit({
      RNGkind(oldkind[1L], oldkind[2L], oldkind[3L])
      if (!is.null(oldseed)) assign(".Random.seed", oldseed, envir = .GlobalEnv)
    }, add = TRUE)
    RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
    s <- .Random.seed
    seeds <- vector("list", nchains)
    for (i in seq_len(nchains)) { s <- parallel::nextRNGStream(s); seeds[[i]] <- s }
  }

  run_chain <- function(i) {
    if (!is.null(seeds)) {
      RNGkind("L'Ecuyer-CMRG")
      assign(".Random.seed", seeds[[i]], envir = .GlobalEnv)
    }
    st <- start
    if (dispersed) {                      # overdispersed starts from the priors
      st[1] <- max(runif(1, py1, py2), 1e-3)
      st[2] <- max(runif(1, pc1, pc2), 1e-3)
      st[3] <- th_lo + sample.int(th_hi - th_lo + 1L, 1L) - 1L
    }
    sampler(dat, m = mcmc, burnin = burnin, thinning = thinning,
            py1 = py1, py2 = py2, pc1 = pc1, pc2 = pc2, t1 = t1, t2 = t2,
            scale = scale, start = st, likelihood = likelihood, prior = prior)
  }

  message("bGMYC4 chains: ", nchains, " x ", mcmc, " steps, cores = ", cores,
          if (dispersed) ", dispersed starts" else ", common start")
  if (cores <= 1L) {
    runs <- lapply(seq_len(nchains), run_chain)
  } else {
    cl <- parallel::makeCluster(min(cores, nchains))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, { library(bGMYC4); library(ape); NULL })
    runs <- parallel::parLapplyLB(cl, seq_len(nchains), run_chain)
  }
  structure(list(chains = runs, nchains = nchains, dispersed = dispersed),
            class = "bgmycchains")
}

#' Convergence diagnostics for replicate chains of one tree (2.1d v2)
#'
#' Rank-normalized split-Rhat (own base-R, matches \pkg{posterior}) and the
#' Geyer ESS triple (basic/bulk/tail), computed on label-invariant quantities:
#' `py`, `pc`, `threshold`, `logpost`, and optionally cluster size / singleton /
#' pairwise conspecificity for `focal_tips` and `pairs`. Rhat is computed ONLY
#' across chains of the SAME tree, never across trees. Gates (declared up
#' front): Rhat < `rhat_limit`, ESS_bulk >= `ess_limit`, ESS_tail >= `ess_limit`;
#' ESS_tail is reported but not gated for the discrete `threshold`.
#' @param chains A `"bgmycchains"` object from [bgmyc.chains()].
#' @param focal_tips,pairs Optional tip labels / tip-label pairs forwarded to
#'   the label-invariant quantity extractor.
#' @param rhat_limit,ess_limit Gate thresholds.
#' @return List with `summary` (data frame), per-chain acceptance and bulk-ESS,
#'   and named vectors `rhat`, `rhat_basic`, `ess_bulk`, `ess_tail`, `ess_basic`.
#' @details Every chain's `par` matrix must have at least 4 columns
#'   (`py`, `pc`, `threshold`, `logpost`); a clear error reports any chain with
#'   fewer. Extra columns are ignored. Guards against custom `sampler`
#'   implementations returning a non-standard `par`.
#' @export
bgmyc.convergence <- function(chains, focal_tips = NULL, pairs = NULL,
                              rhat_limit = 1.01, ess_limit = 400) {
  if (!inherits(chains, "bgmycchains"))
    stop("Expected an object from bgmyc.chains().")
  runs <- chains$chains
  m <- length(runs)
  n <- min(vapply(runs, function(r) nrow(r$par), integer(1)))
  ncols <- vapply(runs, function(r) ncol(r$par), integer(1))
  if (any(ncols < 4L)) {
    bad <- which(ncols < 4L)
    stop("bgmyc.convergence(): 'par' must have at least 4 columns ",
         "(py, pc, threshold, logpost) in every chain; chain(s) ",
         paste(bad, collapse = ", "), " have ",
         paste(ncols[bad], collapse = ", "), " column(s). ",
         "Check the sampler's return value.")
  }
  
  # Per-chain quantity matrices: par columns first ...
  qmats <- lapply(runs, function(r) {
    par <- r$par[seq_len(n), , drop = FALSE]
    M <- par[, c(1, 2, 3, 4), drop = FALSE]
    colnames(M) <- c("py", "pc", "threshold", "logpost")
    M
  })
  # ... then label-invariant partition quantities, if requested.
  if (!is.null(focal_tips) || !is.null(pairs)) {
    cq <- .chain_quantities(chains, focal_tips = focal_tips, pairs = pairs)
    for (k in seq_len(m)) {
      extra_cols <- setdiff(colnames(cq[[k]]), c("threshold", "logpost"))
      qmats[[k]] <- cbind(qmats[[k]], cq[[k]][, extra_cols, drop = FALSE])
    }
  }
  qnames <- colnames(qmats[[1]]); nq <- length(qnames)
  
  rhat <- rhat_basic <- ess_basic <- ess_bulk <- ess_tail <- numeric(nq)
  names(rhat) <- names(rhat_basic) <- qnames
  names(ess_basic) <- names(ess_bulk) <- names(ess_tail) <- qnames
  for (qi in seq_len(nq)) {
    X <- do.call(cbind, lapply(qmats, function(M) M[, qi]))  # iterations x chains
    rhat[qi]       <- .rhat(X)
    rhat_basic[qi] <- .rhat_basic(X)
    ess_basic[qi]  <- .ess_basic(X)
    ess_bulk[qi]   <- .ess_bulk(X)
    ess_tail[qi]   <- .ess_tail(X)
  }
  
  # Per-chain bulk ESS (reference; the gate uses the pooled value above).
  ess_bulk_per_chain <- matrix(NA_real_, m, nq,
                               dimnames = list(paste0("chain", seq_len(m)), qnames))
  for (k in seq_len(m))
    for (qi in seq_len(nq))
      ess_bulk_per_chain[k, qi] <- .ess_bulk(qmats[[k]][, qi])
  ess_bulk_min_chain <- apply(ess_bulk_per_chain, 2, min)
  
  # Acceptance rates (py, pc, threshold only).
  acc <- do.call(rbind, lapply(runs, function(r) as.numeric(r$accept)))
  colnames(acc) <- c("py", "pc", "threshold")
  accept_mean <- stats::setNames(rep(NA_real_, nq), qnames)
  for (pn in intersect(colnames(acc), qnames)) accept_mean[pn] <- mean(acc[, pn])
  
  # Flags against the declared gates.
  flag <- character(nq)
  for (qi in seq_len(nq)) {
    qn <- qnames[qi]; msgs <- character(0)
    if (is.na(rhat[qi])) msgs <- c(msgs, "Rhat NA (degenerate chain?)")
    else if (rhat[qi] > rhat_limit)
      msgs <- c(msgs, sprintf("Rhat %.3f > %.2f", rhat[qi], rhat_limit))
    if (is.na(ess_bulk[qi])) msgs <- c(msgs, "ESS_bulk NA")
    else if (ess_bulk[qi] < ess_limit)
      msgs <- c(msgs, sprintf("ESS_bulk %.0f < %d", ess_bulk[qi], ess_limit))
    if (qn != "threshold") {   # tail gate not applied to the discrete threshold
      if (!is.na(ess_tail[qi]) && ess_tail[qi] < ess_limit)
        msgs <- c(msgs, sprintf("ESS_tail %.0f < %d", ess_tail[qi], ess_limit))
    }
    flag[qi] <- if (length(msgs)) paste(msgs, collapse = "; ") else "OK"
  }
  
  summary <- data.frame(
    parameter = qnames,
    Rhat = round(rhat, 4), Rhat_basic = round(rhat_basic, 4),
    ESS_bulk = round(ess_bulk, 1), ESS_tail = round(ess_tail, 1),
    ESS_basic = round(ess_basic, 1),
    ESS_bulk_min_chain = round(ess_bulk_min_chain, 1),
    accept_mean = round(accept_mean, 3),
    flag = flag, stringsAsFactors = FALSE, row.names = NULL
  )
  list(summary = summary, per_chain_accept = acc,
       per_chain_ess_bulk = ess_bulk_per_chain,
       rhat = rhat, rhat_basic = rhat_basic,
       ess_bulk = ess_bulk, ess_tail = ess_tail, ess_basic = ess_basic)
}

#' Pool replicate chains of one tree into a single sample
#'
#' Concatenates retained samples of chains targeting the SAME conditional
#' posterior into one `"singlebgmyc"` object.
#' @param chains A `"bgmycchains"` object.
#' @return A `"singlebgmyc"` object (see [bgmyc.singlephy()]).
#' @export
bgmyc.pool <- function(chains) {
  if (!inherits(chains, "bgmycchains")) stop("Expected an object from bgmyc.chains().")
  runs <- chains$chains
  out <- list(
    par    = do.call(rbind, lapply(runs, function(r) r$par)),
    accept = colMeans(do.call(rbind, lapply(runs, function(r) as.numeric(r$accept)))),
    tree   = runs[[1]]$tree,
    mrca   = runs[[1]]$mrca,          # <- запятая обязательна
    priors = runs[[1]]$priors         # <- новое поле
  )
  class(out) <- "singlebgmyc"
  out
}
