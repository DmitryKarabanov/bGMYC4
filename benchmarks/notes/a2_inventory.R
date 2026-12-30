# a2_inventory.R -- read-only A2 inventory: Suggests usage, orphan helpers,
# unused imports. Base R only. Run from the repo root.
repo <- normalizePath(".")
fs <- list.files(repo, pattern = "\\.(R|r|Rmd)$", recursive = TRUE, full.names = TRUE)
fs <- fs[grepl("/(R|tests|vignettes|inst)/", fs)]
txt <- setNames(lapply(fs, readLines, warn = FALSE),
                sub(paste0("^", repo, "/"), "", fs))
r_txt <- txt[grepl("^R/", names(txt))]
r_lines <- unlist(r_txt, use.names = FALSE)

cat("== 1. Suggests usage ==\n")
sg <- unname(read.dcf(file.path(repo, "DESCRIPTION"), "Suggests")[1, 1])
sg <- trimws(sub("\\(.*\\)", "", trimws(strsplit(sg, ",")[[1]])))
for (p in sg) {
  pat <- paste0(p, "::|requireNamespace\\(\"", p, "\"|library\\(", p, "\\)")
  hit <- vapply(txt, function(l) any(grepl(pat, l)), logical(1))
  cat(sprintf("%-12s %2d  %s\n", p, sum(hit),
              paste(head(names(txt)[hit], 3L), collapse = ", ")))
}

cat("\n== 2. Dot-prefixed helpers with zero call sites in R/ ==\n")
defs <- unlist(lapply(r_txt, function(l) {
  d <- grep("^\\s*\\.[A-Za-z0-9._]*\\s*<-\\s*function", l, value = TRUE)
  sub("^\\s*(\\.[A-Za-z0-9._]*)\\s*<-\\s*function.*$", "\\1", d)
}), use.names = FALSE)
for (n in sort(unique(defs))) {
  if (sum(grepl(paste0(gsub("\\.", "\\\\.", n), "\\s*\\("), r_lines)) == 0L)
    cat("ORPHAN?", n, "\n")
}
cat("internal helpers defined:", length(unique(defs)), "\n")

cat("\n== 3. importFrom entries with zero unqualified call sites in R/ ==\n")
ns <- paste(readLines(file.path(repo, "NAMESPACE")), collapse = " ")
for (e in regmatches(ns, gregexpr("importFrom\\([^)]*\\)", ns))[[1]]) {
  parts <- trimws(strsplit(sub("\\)$", "", sub("^importFrom\\(\\s*", "", e)), ",")[[1]])
  for (f in parts[-1L]) {
    pat <- paste0("(^|[^A-Za-z0-9._])", gsub("\\.", "\\\\.", f), "\\s*\\(")
    if (sum(grepl(pat, r_lines)) == 0L) cat("UNUSED? ", parts[1L], "::", f, "\n", sep = "")
  }
}
