# Map BEAST2 clade posteriors onto the analysis tree by clade membership
# LOCAL ONLY
# Run: devtools::load_all(); source("C:/GEN/bosmina_data/viz_beast_pp.R")

if (!requireNamespace("treeio", quietly = TRUE))
  stop("Package 'treeio' is required (BiocManager::install('treeio'))")

mc <- readRDS("benchmarks/bosmina/mcc_comparison.rds")
tr_ana <- mc$full$pooled$tree

tb <- treeio::read.beast("benchmarks/bosmina/Bosmina.tree")
tr_b <- tb@phylo
dat <- tb@data
ntip_b <- length(tr_b$tip.label)

# Posterior per internal node (phylo numbering)
# treeio stores node ids as character: coerce explicitly, never compare raw
cat("node id class:", class(dat$node)[1],
    "| posterior class:", class(dat$posterior)[1], "\n")
nid <- suppressWarnings(as.integer(as.character(dat$node)))
pval <- suppressWarnings(as.numeric(as.character(dat$posterior)))
if (anyNA(nid)) stop("Non-integer node ids in BEAST annotations")

pp_b <- rep(NA_real_, tr_b$Nnode)
ii <- nid > ntip_b
pp_b[nid[ii] - ntip_b] <- pval[ii]
cat("Internal nodes with posterior:", sum(!is.na(pp_b)), "of", tr_b$Nnode, "\n")

# Descendant tip sets, restricted to the analysis taxon set
keep <- tr_ana$tip.label
desc_b <- .tip_descendants(tr_b)
n_all <- vapply(desc_b, length, integer(1))
keys_b <- vapply(desc_b, function(ix) {
  labs <- tr_b$tip.label[ix]
  labs <- labs[labs %in% keep]
  if (!length(labs)) return("")
  paste(sort(labs), collapse = "\r")
}, character(1))

# Deduplicate: among nodes sharing a restricted clade, keep the MRCA
# (smallest total descendant count; ancestors carry extra outgroup tips)
ok <- nzchar(keys_b)
o <- order(n_all[ok])
kb <- keys_b[ok][o]
pb <- pp_b[ok][o]
first <- !duplicated(kb)
map_keys <- kb[first]
map_pp <- pb[first]

# Match analysis nodes
desc_t <- .tip_descendants(tr_ana)
keys_t <- vapply(desc_t, function(ix)
  paste(sort(tr_ana$tip.label[ix]), collapse = "\r"), character(1))
idx <- match(keys_t, map_keys)
pp_ana <- map_pp[idx]

cat("=== Mapping gate ===\n")
cat("Matched:", sum(!is.na(idx)), "of", tr_ana$Nnode, "\n")
cat("Unmatched:", sum(is.na(idx)), "\n")
cat("BEAST clade keys (unique, restricted):", length(map_keys), "\n")
cat("Posterior range on analysis tree:",
    paste(round(range(pp_ana, na.rm = TRUE), 4), collapse = " - "), "\n")
cat("Nodes with posterior < 0.5:", sum(pp_ana < 0.5, na.rm = TRUE), "\n")
cat("Nodes with posterior >= 0.95:", sum(pp_ana >= 0.95, na.rm = TRUE), "\n")

saveRDS(pp_ana, "benchmarks/bosmina/local_beast_pp_601.rds")
cat("Saved: benchmarks/bosmina/local_beast_pp_601.rds\n")