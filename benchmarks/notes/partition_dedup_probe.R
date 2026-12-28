## dedup probe v2: graft frozen par onto tree-derived complete objects.
## LOCAL, no package changes. Fresh R session, package root.
devtools::load_all(".")
fx <- readRDS("benchmarks/bosmina/local_k3_fixtures.rds")

complete <- function(stripped) {
  if (inherits(stripped, "multibgmyc")) {
    out <- lapply(stripped, complete); class(out) <- "multibgmyc"; return(out)
  }
  set.seed(1)
  base <- suppressMessages(bgmyc.singlephy(stripped$tree,
                                           mcmc = 200, burnin = 20, thinning = 10))
  base$par <- stripped$par
  base
}

report <- function(lab, obj) {
  res <- complete(obj)
  visited <- if (inherits(res, "multibgmyc"))
    sum(vapply(res, function(z) length(unique(z$par[, 3])), integer(1)))
  else length(unique(res$par[, 3]))
  p <- bgmyc.partitions(res)
  data.frame(fixture = lab, visited = visited, unique = p$n_unique,
             ratio = round(p$n_unique / visited, 3))
}

rows <- lapply(names(fx), function(nm) report(nm, fx[[nm]]$obj))
print(do.call(rbind, rows), row.names = FALSE)
cat("validation: expect MCC_601 unique=44, MCC_220 unique=68, B1 unique=297\n")