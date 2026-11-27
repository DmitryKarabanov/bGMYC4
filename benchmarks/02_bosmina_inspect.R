# benchmarks/02_bosmina_inspect.R — диагностика файлов Bosmina
library(ape)

f_cons  <- "C:/GEN/bosmina_data/Bosmina.tree"
f_trees <- "C:/GEN/bosmina_data/Bosmina.trees"

read_any <- function(f) {                      # пробуем Newick, потом NEXUS
  x <- try(ape::read.tree(f), silent = TRUE)
  if (!inherits(x, "try-error")) return(x)
  x <- try(ape::read.nexus(f), silent = TRUE)
  if (!inherits(x, "try-error")) return(x)
  stop("Файл не прочитался: ", f, " — пришлите текст ошибки, подберём читалку.")
}

cons  <- read_any(f_cons)
trees <- read_any(f_trees)

cat("=== КОНСЕНСУС ===\n")
cat("Кончиков:", length(cons$tip.label), "\n")
cat("Ультраметрическое:", ape::is.ultrametric(cons), "\n")
cat("Полностью бинарное:", ape::is.binary(cons), "\n")
te <- cons$edge[, 2] <= length(cons$tip.label)
cat("Концевых ветвей нулевой длины:", sum(cons$edge.length[te] <= 1e-12), "\n")
cat("Метки аутгруппы:",
    grep("bosminopsis", cons$tip.label, ignore.case = TRUE, value = TRUE), "\n")

cat("\n=== ВЫБОРКА ДЕРЕВЬЕВ ===\n")
if (inherits(trees, "multiPhylo")) {
  cat("Деревьев:", length(trees), "\n")
  nt <- vapply(trees, function(t) length(t$tip.label), integer(1))
  cat("Кончиков: от", min(nt), "до", max(nt), "\n")
  labs <- lapply(trees, function(t) sort(t$tip.label))
  cat("Наборы меток одинаковы у всех:",
      all(vapply(labs, function(x) identical(x, labs[[1]]), logical(1))), "\n")
  k <- min(50, length(trees))
  cat("Ультраметричны (первые", k, "):",
      sum(vapply(trees[seq_len(k)], ape::is.ultrametric, logical(1))), "\n")
  cat("Бинарны (первые", k, "):",
      sum(vapply(trees[seq_len(k)], ape::is.binary, logical(1))), "\n")
} else {
  cat("В файле одно дерево. Кончиков:", length(trees$tip.label), "\n")
}