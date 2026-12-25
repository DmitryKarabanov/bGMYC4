# a2_r23.R -- sections 2 & 3, Windows-safe: direct R/ listing, no prefix strip.
repo <- normalizePath(".", winslash = "/")
rdir <- file.path(repo, "R")
r_files <- list.files(rdir, pattern = "\\.(R|r)$", full.names = TRUE)
cat("scanned:", rdir, "-> found", length(r_files), "files\n")
stopifnot(length(r_files) > 0L)

r_txt <- setNames(lapply(r_files, readLines, warn = FALSE), basename(r_files))
r_lines <- unlist(r_txt, use.names = FALSE)
cat("R/ files:", length(r_txt), "| R/ lines:", length(r_lines), "\n")

cat("\n== 2. Dot-prefixed helpers with zero call sites in R/ ==\n")
defs <- unlist(lapply(r_txt, function(l) {
  d <- grep("^\\s*\\.[A-Za-z0-9._]*\\s*<-\\s*function", l, value = TRUE)
  sub("^\\s*(\\.[A-Za-z0-9._]*)\\s*<-\\s*function.*$", "\\1", d)
}), use.names = FALSE)
defs <- sort(unique(defs))
cat("internal helpers defined:", length(defs), "\n")
for (n in defs) {
  if (sum(grepl(paste0(gsub("\\.", "\\\\.", n), "\\s*\\("), r_lines)) == 0L)
    cat("ORPHAN?", n, "\n")
}

cat("\n== 3. importFrom entries with zero unqualified call sites in R/ ==\n")
ns <- paste(readLines(file.path(repo, "NAMESPACE")), collapse = " ")
imp <- regmatches(ns, gregexpr("importFrom\\([^)]*\\)", ns))[[1]]
cat("importFrom blocks:", length(imp), "\n")
for (e in imp) {
  parts <- trimws(strsplit(sub("\\)$", "", sub("^importFrom\\(\\s*", "", e)), ",")[[1]])
  for (f in parts[-1L]) {
    pat <- paste0("(^|[^A-Za-z0-9._])", gsub("\\.", "\\\\.", f), "\\s*\\(")
    if (sum(grepl(pat, r_lines)) == 0L) cat("UNUSED? ", parts[1L], "::", f, "\n", sep = "")
  }
}
