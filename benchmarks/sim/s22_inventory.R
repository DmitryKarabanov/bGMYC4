SD <- "C:/GEN/bGMYC4/benchmarks/sim"
D <- read.csv(file.path(SD,"s22_prior_grid.csv"), stringsAsFactors = FALSE)
D <- D[!D[["baseline"]], ]
LOG <- file.path(SD,"step22d_inventory.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s,"\n"); out <<- c(out,s)
writeLines(out, LOG, useBytes = TRUE) }
say("Инвентарь яруса 1 (после 2.2d-fix). Старт: ", format(Sys.time()))
for (nm in unique(D[["dataset"]])) {
  z <- D[D[["dataset"]] == nm, ]
  s <- z[z[["tier2"]] > 0, ]                      # было: числовой индекс — баг
  say(sprintf("%-9s материальных %2d/%d | провалов ворот %d | ярус 2: %s",
              nm, sum(z[["material"]] > 0), nrow(z), sum(z[["gate_fails"]] > 0),
              if (nrow(s)) paste(sprintf("py%.1f/pc%.1f", s[["py2"]], s[["pc2"]]), collapse = " ") else "—"))
}
say("ВСЕГО в ярус 2: ", sum(D[["tier2"]] > 0), " из ", nrow(D))
say("ГОТОВО")