## ══ 0.5 · Визуальный осмотр симулированных деревьев ══
REPO <- "C:/GEN/bGMYC4"; SD <- file.path(REPO, "benchmarks", "sim")
FIG <- file.path(SD, "figures"); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
source(file.path(SD, "simulate.R"), encoding = "UTF-8")   # демо прогонится заново, ~15 с
suppressPackageStartupMessages({library(ape); library(bGMYC4)})

sp_index <- function(tr, truth) as.integer(factor(truth[tr$tip.label]))
node_span <- function(tr, spid) {
  nt <- ape::Ntip(tr); nn <- tr$Nnode
  lo <- integer(nt + nn); hi <- integer(nt + nn)
  lo[seq_len(nt)] <- spid; hi[seq_len(nt)] <- spid
  e <- ape::reorder.phylo(tr, "postorder")$edge
  for (i in seq_len(nrow(e))) {
    a <- e[i, 1]; b <- e[i, 2]
    if (lo[a] == 0L) { lo[a] <- lo[b]; hi[a] <- hi[b] }
    else { lo[a] <- min(lo[a], lo[b]); hi[a] <- max(hi[a], hi[b]) }
  }
  list(lo = lo, hi = hi)
}
oracle_cut <- function(tr, truth) {
  h <- stats::as.hclust(tr); hs <- sort(unique(h$height))
  cand <- hs[-length(hs)] + diff(hs) / 2
  tv <- truth[tr$tip.label]; best <- -1; bc <- cand[1]
  for (ct in cand) { f <- pair_f1(tv, stats::cutree(h, h = ct))
  if (!is.na(f) && f > best) { best <- f; bc <- ct } }
  list(f1 = best, cut = bc)
}
draw_tree <- function(s, tag) {
  tr <- s$tree; spid <- sp_index(tr, s$truth); S <- s$S
  pal <- grDevices::hcl.colors(S, "Dark 3")
  sp <- node_span(tr, spid)
  within <- sp$lo[tr$edge[, 2]] == sp$hi[tr$edge[, 2]]
  ec <- ifelse(within, pal[sp$lo[tr$edge[, 2]]], "grey55")
  H <- max(ape::node.depth.edgelength(tr)); oc <- oracle_cut(tr, s$truth)
  plot(tr, show.tip.label = FALSE, edge.color = ec, edge.width = 1.3,
       direction = "rightwards", x.lim = c(0, H * 1.02))
  abline(v = H - oc$cut, col = "#0055FF", lty = 2, lwd = 2)
  abline(v = H - s$diag$min_spec_time, col = "#CC0000", lty = 3, lwd = 2)
  axisPhylo()
  title(main = sprintf("%s: %d видов, 601 особь; оракул F1 = %.4f; перекрытие %d видов",
                       tag, S, oc$f1, s$diag$n_overlap), cex.main = 1)
  legend("bottomleft", bty = "n", cex = 0.75, lwd = 2, lty = c(1, 1, 2, 3),
         col = c("grey55", pal[1], "#0055FF", "#CC0000"),
         legend = c("серое — ствол видообразования", "цвет — крона вида (коалесценция)",
                    "синий пунктир — лучший порог (оракул)",
                    "красный точечный — самое молодое видообразование"))
  cat(tag, ": оракул F1 =", round(oc$f1, 4), "; порог =", round(oc$cut, 5),
      "; молодое видообразование =", round(s$diag$min_spec_time, 5), "\n")
  invisible(oc)
}

pdf(file.path(FIG, "sim_trees.pdf"), width = 11, height = 16)
S40 <- NULL
for (S in c(20L, 40L, 60L)) {
  s <- sim_s1a(S, seed = S)
  if (S == 40L) S40 <- s
  draw_tree(s, paste0("S=", S))
}
## Увеличение: крона самого обильного вида
tr <- S40$tree; tb <- table(S40$truth[tr$tip.label]); big <- names(which.max(tb))
tips <- names(S40$truth)[S40$truth == big]
sub <- ape::extract.clade(tr, ape::getMRCA(tr, tips))
plot(sub, show.tip.label = TRUE, cex = 0.55, edge.color = "#0066CC", edge.width = 1.6)
axisPhylo(); title(main = sprintf("Крона вида %s: %d особей (S=40)", big, length(tips)))
## Обилия
par(mar = c(5, 4, 4, 2))
ab <- sort(as.integer(tb), decreasing = TRUE)
barplot(ab, col = ifelse(ab == 1L, "#CC0000", "#0066CC"), border = NA,
        ylab = "особей", xlab = "виды (по убыванию обилия)",
        main = "S=40: обилия видов; красные — синглтоны")
dev.off()

png(file.path(FIG, "sim_S40.png"), width = 1400, height = 2000, res = 150)
draw_tree(S40, "S=40")
dev.off()
cat("Сохранено:", file.path(FIG, "sim_trees.pdf"), "и sim_S40.png\n")