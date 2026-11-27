# benchmarks/03b_bosmina_checks.R — быстрые проверки после подготовки
library(ape)

f_cons <- "C:/GEN/bosmina_data/Bosmina.tree"
cons <- try(ape::read.tree(f_cons), silent = TRUE)
if (inherits(cons, "try-error")) cons <- ape::read.nexus(f_cons)

og <- grep("bosminopsis", cons$tip.label, ignore.case = TRUE, value = TRUE)
cat("Аутгруппа к удалению:", length(og), "кончика\n")
cat("Аутгруппа монофилетична в MCC:", ape::is.monophyletic(cons, og), "\n")

ing <- setdiff(cons$tip.label, og)
cat("Ингруппа:", length(ing), "кончиков | из них с 'Bosmina' в метке:",
    sum(grepl("bosmina", ing, ignore.case = TRUE)), "\n")
cat("Примеры меток ингруппы:\n"); print(head(ing, 8))

tr <- readRDS("benchmarks/bosmina/trees_post_burnin_noOG.rds")
cat("\nПодготовленный набор:", length(tr), "деревьев,",
    length(tr[[1]]$tip.label), "кончиков\n")
cat("Бинарны:", sum(vapply(tr, ape::is.binary, logical(1))), "из", length(tr), "\n")
cat("Ультраметричны:", sum(vapply(tr, ape::is.ultrametric, logical(1))), "из", length(tr), "\n")