# ── T2a: независимый набор v24 — генерация и заморозка ДО скана ──────────
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages({ library(bGMYC4); library(ape) })
source(file.path(SD, "fixture_lib.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dir.create(file.path(SD, "v24"), showWarnings = FALSE)

sizes <- c(20L, 40L, 60L); R <- 20L
keep <- list(); rej <- list(); man <- list()
for (S in sizes) for (r in seq_len(R)) {
  seed <- 24000000L + 1000L * S + r
  nm   <- sprintf("v24_S%d_r%02d", S, r)
  s    <- sim_s1a(S, N = 601L, seed = seed, crown_mode = "stem")
  dp_ok <- tryCatch({ bGMYC4::bgmyc.dataprep(s$tree); TRUE }, error = function(e) FALSE)
  ok <- (s$diag$min_term > 0) && dp_ok
  if (ok) {
    keep[[nm]] <- list(name = nm, S = S, r = r, seed = seed, tree = s$tree,
                       truth = s$truth, n = s$n, diag = s$diag)
  } else {
    rej[[nm]] <- data.frame(name = nm, S = S, r = r, seed = seed,
                            min_term = s$diag$min_term, dataprep_ok = dp_ok)
  }
  man[[length(man) + 1L]] <- data.frame(
    name = nm, S = S, r = r, seed = seed, retained = ok,
    n_tips = ape::Ntip(s$tree), min_term = s$diag$min_term,
    n_singletons = s$diag$n_singletons, min_spec_time = s$diag$min_spec_time)
}
manifest <- do.call(rbind, man)
saveRDS(keep, file.path(SD, "v24", "fixtures.rds"))
write.csv(manifest, file.path(SD, "v24", "manifest.csv"), row.names = FALSE)
if (length(rej))
  write.csv(do.call(rbind, rej), file.path(SD, "v24", "rejected.csv"), row.names = FALSE)

cat("v24: сохранено", length(keep), "из", nrow(manifest),
    "| отбраковано", length(rej), "\n")
print(table(manifest$S, manifest$retained))
cat("синглтоны (медиана по S):\n")
print(tapply(manifest$n_singletons, manifest$S, median))
cat("md5 fixtures.rds:",
    unname(tools::md5sum(file.path(SD, "v24", "fixtures.rds"))), "\n")