# version_audit.R -- read-only audit of version labels and partitions export.
# NOTE: read.dcf() returns a one-row matrix; [1, 1] carries the column name.
# Always unname() before identical() -- project lesson K3, repeated here.
repo <- normalizePath(".")
desc_ver <- unname(read.dcf(file.path(repo, "DESCRIPTION"), "Version")[1, 1])
news_ver <- unname(sub("^#\\s*bGMYC4\\s*", "",
                       readLines(file.path(repo, "NEWS.md"), n = 1)))
inst_ver <- tryCatch(as.character(packageVersion("bGMYC4")),
                     error = function(e) NA_character_)
stopifnot(is.character(desc_ver), length(desc_ver) == 1L,
          is.null(names(desc_ver)))
ns <- readLines(file.path(repo, "NAMESPACE"))
gates <- c(
  desc_is_441       = identical(desc_ver, "4.4.1"),
  news_is_441       = identical(news_ver, "4.4.1"),
  desc_news_match   = identical(desc_ver, news_ver),
  installed_match   = identical(inst_ver, desc_ver),
  src_export_parts  = any(grepl("^export\\(plot\\.interactive\\.partitions\\)$", ns)),
  inst_export_parts = tryCatch("plot.interactive.partitions" %in%
                                 getNamespaceExports("bGMYC4"),
                               error = function(e) FALSE)
)
cat("DESCRIPTION:", desc_ver, "| NEWS:", news_ver, "| installed:", inst_ver, "\n")
for (nm in names(gates)) cat(sprintf("%s %s\n", nm, gates[[nm]]))
