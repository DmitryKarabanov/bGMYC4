# benchmarks/03_bosmina_prepare.R — подготовка набора Bosmina, без MCMC
library(ape)

f_cons <- "C:/GEN/bosmina_data/Bosmina.tree"
f_trees <- "C:/GEN/bosmina_data/Bosmina.trees"
burnin_frac <- 0.20                       # та же доля, что в TreeAnnotator

read_any <- function(f) {
  x <- try(ape::read.tree(f), silent = TRUE)
  if (!inherits(x, "try-error")) return(x)
  x <- try(ape::read.nexus(f), silent = TRUE)
  if (!inherits(x, "try-error")) return(x)
  stop("Не прочитался файл: ", f)
}
cons <- read_any(f_cons); trees <- read_any(f_trees)

cat("=== 1. ИСХОДНО ===\n")
cat("Деревьев:", length(trees), "| кончиков:", length(trees[[1]]$tip.label), "\n")
rh <- vapply(trees, function(t) max(node.depth.edgelength(t)), numeric(1))
cat("Высота корня: дерево №1 =", signif(rh[1], 5),
    "| медиана остальных =", signif(median(rh[-1]), 5), "\n")

cat("\n=== 2. КОНСЕНСУС (MCC) ===\n")
cat("Ультраметрическое:", ape::is.ultrametric(cons),
    "| бинарное:", ape::is.binary(cons), "\n")
te <- cons$edge[, 2] <= length(cons$tip.label)
cat("Концевых ветвей нулевой длины:", sum(cons$edge.length[te] <= 1e-12), "\n")
og <- grep("bosminopsis", cons$tip.label, ignore.case = TRUE, value = TRUE)
cat("Метки аутгруппы:", paste(og, collapse = ", "), "\n")
if (length(og) == 0) cat("ВНИМАНИЕ: аутгруппа не найдена — пришлите метки кончиков.\n")

cat("\n=== 3. BURN-IN ===\n")
trees <- trees[-1]                        # убираем стартовое дерево BEAST2
n_all <- length(trees); n_burn <- floor(burnin_frac * n_all)
trees <- trees[(n_burn + 1):n_all]
cat("После удаления стартового:", n_all, "| отброшено:", n_burn,
    "| осталось:", length(trees), "\n")

cat("\n=== 4. ПРОВЕРКА ВСЕХ ДЕРЕВЬЕВ ===\n")
labs1 <- sort(trees[[1]]$tip.label)
cat("Метки одинаковы у всех:",
    all(vapply(trees, function(t) identical(sort(t$tip.label), labs1), logical(1))), "\n")
cat("Ультраметричны:", sum(vapply(trees, ape::is.ultrametric, logical(1))),
    "из", length(trees), "\n")
cat("Бинарны:", sum(vapply(trees, ape::is.binary, logical(1))), "из", length(trees), "\n")

cat("\n=== 5. ОБРЕЗКА АУТГРУППЫ ===\n")
if (length(og) > 0) {
  trees <- lapply(trees, function(t) ape::drop.tip(t, og)); class(trees) <- "multiPhylo"
  cons  <- ape::drop.tip(cons, og)
}
cat("Кончиков после обрезки:", length(trees[[1]]$tip.label), "\n")
cat("Ультраметричны после обрезки:",
    sum(vapply(trees, ape::is.ultrametric, logical(1))), "из", length(trees), "\n")

cat("\n=== 6. НУЛЕВЫЕ КОНЦЕВЫЕ ВЕТВИ ===\n")
zt <- vapply(trees, function(t) {
  te <- t$edge[, 2] <= length(t$tip.label); sum(t$edge.length[te] <= 1e-12)
}, integer(1))
cat("В выборке: мин", min(zt), "| медиана", median(zt), "| макс", max(zt), "\n")

dir.create("benchmarks/bosmina", recursive = TRUE, showWarnings = FALSE)
saveRDS(trees, "benchmarks/bosmina/trees_post_burnin_noOG.rds")
saveRDS(cons,  "benchmarks/bosmina/consensus_noOG.rds")
saveRDS(list(date = Sys.time(), burnin_frac = burnin_frac,
             n_after_burnin = length(trees), n_tips = length(trees[[1]]$tip.label),
             outgroup = og, zero_tips_median = median(zt), session = sessionInfo()),
        "benchmarks/bosmina/prepare_meta.rds")
cat("\nГотово. Подготовленный набор сохранён в benchmarks/bosmina/\n")