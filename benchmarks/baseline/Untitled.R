REPO <- "C:/GEN/bGMYC4"; BD <- file.path(REPO, "benchmarks", "baseline")
options(renv.consent = TRUE)
try(renv::consent(provided = TRUE), silent = TRUE)
tmp <- tempfile("renvlock_"); dir.create(tmp)
renv::snapshot(project = tmp, library = .libPaths(),
               packages = c("ape", "aricode", "posterior", "renv"),
               lockfile = file.path(tmp, "renv.lock"), prompt = FALSE)
ok <- file.exists(file.path(tmp, "renv.lock"))
if (ok) file.copy(file.path(tmp, "renv.lock"), file.path(BD, "renv.lock"), overwrite = TRUE)
unlink(tmp, recursive = TRUE)
cat("renv.lock обновлён:", ok, "\n")