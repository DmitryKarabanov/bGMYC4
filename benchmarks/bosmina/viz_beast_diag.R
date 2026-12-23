# Diagnostics: BEAST2 MCC tree vs analysis snapshot
# LOCAL ONLY
# Run: source("C:/GEN/bosmina_data/viz_beast_diag.R")

if (!requireNamespace("treeio", quietly = TRUE))
  stop("Package 'treeio' is required (BiocManager::install('treeio'))")

mc <- readRDS("benchmarks/bosmina/mcc_comparison.rds")
tr_ana <- mc$full$pooled$tree

tb <- treeio::read.beast("benchmarks/bosmina/Bosmina.tree")
tr_beast <- tb@phylo
dat <- tb@data

cat("=== BEAST2 MCC tree ===\n")
cat("Tips:", length(tr_beast$tip.label), "| internal nodes:", tr_beast$Nnode, "\n")
cat("Annotation columns:", paste(colnames(dat), collapse = ", "), "\n")

post_col <- intersect(c("posterior", "prob", "Posterior", "PROB"), colnames(dat))
cat("Posterior column:", if (length(post_col)) post_col[1] else "NOT FOUND", "\n")
if (length(post_col)) {
  v <- dat[[post_col[1]]]
  cat("Posterior range:", paste(round(range(v, na.rm = TRUE), 4), collapse = " - "),
      "| NA:", sum(is.na(v)), "of", length(v), "\n")
}
cat("node.label present:", !is.null(tr_beast$node.label), "\n")
cat("Negative edges:", sum(tr_beast$edge.length < 0),
    "| min length:", signif(min(tr_beast$edge.length), 6), "\n")

cat("\n=== Analysis snapshot tree ===\n")
cat("Tips:", length(tr_ana$tip.label), "| internal nodes:", tr_ana$Nnode, "\n")
cat("Negative edges:", sum(tr_ana$edge.length < 0), "\n")

cat("\n=== Label comparison ===\n")
a <- tr_ana$tip.label
b <- tr_beast$tip.label
cat("Identical order:", identical(a, b), "\n")
cat("Identical sets:", setequal(a, b), "\n")
cat("In analysis, not in BEAST:", length(setdiff(a, b)), "\n")
cat("In BEAST, not in analysis:", length(setdiff(b, a)), "\n")
cat("BEAST labels containing '|':", sum(grepl("|", b, fixed = TRUE)), "\n")

b_norm <- gsub("|", "_", b, fixed = TRUE)
cat("After | -> _ : identical sets:", setequal(a, b_norm), "\n")
extra <- head(setdiff(b_norm, a), 10)
cat("Extra BEAST tips (first 10):", paste(extra, collapse = ", "), "\n")