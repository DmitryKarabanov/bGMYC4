# ── 2.5b: семья s4 — генерация и заморозка 420 деревьев ДО прогонов ─────
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dir.create(file.path(SD, "s4"), showWarnings = FALSE)

sizes <- c(20L, 40L, 60L); R <- 20L
cells <- c("base", "A_rand_20", "A_rand_40", "A_clade_20", "A_clade_40", "B_p50", "B_p25")
spec <- list(sizes = sizes, R = R, N = 601L, seed_base = 27000000L, cells = cells,
             A_frac = c(0.2, 0.4), B_p = c(0.5, 0.25), margin = -0.05,
             zone_gap = 10, zone_gap_share = 0.9, alarm_F1 = 0.90)
ultra_ok <- function(tr) {
  h <- ape::node.depth.edgelength(tr)[seq_len(ape::Ntip(tr))]
  diff(range(h)) < 1e-8
}
min_term <- function(tr) min(tr$edge.length[tr$edge[, 2] <= ape::Ntip(tr)])
prune <- function(tr, truth, cell, vseed) {
  if (cell == "base") return(tr)
  sp <- truth[tr$tip.label]; sp_names <- sort(unique(sp))
  tips_by <- split(tr$tip.label, sp)[sp_names]; S <- length(sp_names)
  set.seed(vseed)
  if (cell %in% c("A_rand_20", "A_rand_40")) {
    f <- if (cell == "A_rand_20") 0.2 else 0.4
    dt <- unlist(tips_by[sample(sp_names, round(f * S))], use.names = FALSE)
    return(ape::drop.tip(tr, dt))
  }
  if (cell %in% c("A_clade_20", "A_clade_40")) {
    f <- if (cell == "A_clade_20") 0.2 else 0.4
    reps <- vapply(tips_by, function(x) sort(x)[1], character(1))
    st <- ape::keep.tip(tr, unname(reps))
    internal <- (ape::Ntip(st) + 1L):(ape::Ntip(st) + ape::Nnode(st))
    cnt <- vapply(internal, function(nd) ape::Ntip(ape::extract.clade(st, nd)), integer(1))
    cand <- which(cnt >= 2L & cnt <= S - 1L)
    best <- cand[which.min(abs(cnt[cand] - round(f * S)))]
    drop_sp <- truth[ape::extract.clade(st, internal[best])$tip.label]
    return(ape::drop.tip(tr, unlist(tips_by[drop_sp], use.names = FALSE)))
  }
  p <- if (cell == "B_p50") 0.5 else 0.25
  keep_tips <- character(0)
  for (s in sp_names) {
    tt <- tips_by[[s]]; ni <- length(tt)
    nk <- max(1L, sum(stats::runif(ni) < p))
    sel <- if (nk >= ni) seq_len(ni) else sample.int(ni, nk)
    keep_tips <- c(keep_tips, tt[sel])
  }
  ape::keep.tip(tr, keep_tips)
}

fix <- list(); man <- list(); rej <- list()
for (S in sizes) for (r in seq_len(R)) {
  seed <- 27000000L + 1000L * S + r
  base <- sprintf("s4_S%d_r%02d", S, r)
  s0 <- sim_s1a(S, N = 601L, seed = seed, crown_mode = "stem")
  for (ci in seq_along(cells) - 1L) {
    cell <- cells[ci + 1L]; vseed <- seed * 10L + ci
    tr2 <- prune(s0$tree, s0$truth, cell, vseed)
    if (!ultra_ok(tr2)) tr2 <- bGMYC4::fix_ultrametric(tr2)
    truth2 <- s0$truth[tr2$tip.label]; S_obs <- length(unique(truth2))
    tab <- table(truth2); mt <- min_term(tr2)
    ok <- (mt > 0) && ultra_ok(tr2) && ape::Ntip(tr2) >= 2L
    if (r == 1L)
      ok <- ok && tryCatch({ bGMYC4::bgmyc.dataprep(tr2); TRUE }, error = function(e) FALSE)
    key <- paste0(base, "__", cell)
    if (ok) fix[[key]] <- list(name = key, base = base, cell = cell, S = S, r = r,
                               seed = seed, vseed = vseed, tree = tr2, truth = truth2,
                               S_obs = S_obs)
    else rej[[key]] <- data.frame(name = key, min_term = mt)
    man[[length(man) + 1L]] <- data.frame(name = key, base = base, cell = cell,
                                          S = S, r = r, seed = seed, vseed = vseed, n_tips = ape::Ntip(tr2), S_obs = S_obs,
                                          n_sp_dropped = S - S_obs, frac_sp_dropped = round((S - S_obs) / S, 3),
                                          n_singletons = sum(tab == 1L), sing_frac = round(sum(tab == 1L) / S_obs, 3),
                                          min_term = mt, retained = ok)
  }
}
manifest <- do.call(rbind, man)
saveRDS(fix, file.path(SD, "s4", "fixtures.rds"))
saveRDS(spec, file.path(SD, "s4", "spec.rds"))
write.csv(manifest, file.path(SD, "s4", "manifest.csv"), row.names = FALSE)
if (length(rej)) write.csv(do.call(rbind, rej), file.path(SD, "s4", "rejected.csv"), row.names = FALSE)
cat("s4: сохранено", length(fix), "из", nrow(manifest), "| отбраковано", length(rej), "\n")
print(table(manifest$cell, manifest$retained))
cat("\nмедианы n_tips / S_obs / sing_frac по ячейкам:\n")
print(aggregate(cbind(n_tips, S_obs, sing_frac) ~ cell, manifest, median))
cat("\nреализованная доля удалённых видов (A-ячейки):\n")
print(aggregate(frac_sp_dropped ~ cell, manifest[substr(manifest$cell, 1, 1) == "A", ], median))
cat("md5 fixtures.rds:", unname(tools::md5sum(file.path(SD, "s4", "fixtures.rds"))), "\n")