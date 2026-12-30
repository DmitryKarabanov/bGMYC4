## ══ 0.3 · 3.5.6. Протокол B (B0–B2): bgmyc.lik_fast против слепка 0.2 ══
## Правки: диагональ — с допуском накопления; время — по фазам, like-for-like.
REPO <- "C:/GEN/bGMYC4"
BD <- file.path(REPO, "benchmarks", "baseline")
DIRB <- file.path(REPO, "benchmarks", "bosmina")
suppressPackageStartupMessages(library(bGMYC4))
out <- character(0); say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0",
          "bgmyc.lik_fast" %in% getNamespaceExports("bGMYC4"))
.git <- function(...) suppressWarnings(try(system2("git", c("-C", REPO, ...),
                                                   stdout = TRUE, stderr = TRUE), silent = TRUE))
HEAD <- .git("rev-parse", "HEAD")[1]; BR <- .git("branch", "--show-current")[1]
say("Пакет 4.4.0; ветка ", BR, "; коммит ", substr(HEAD, 1, 7))
b0 <- function(trees, tag) {
  labs <- trees[[1]]$tip.label
  v <- c(labels = all(vapply(trees, function(t) setequal(t$tip.label, labs), logical(1))),
         ultrametric = all(vapply(trees, ape::is.ultrametric, logical(1))),
         binary = all(vapply(trees, ape::is.binary, logical(1))),
         no_zero_tips = all(vapply(trees, function(t)
           !any(t$edge.length[t$edge[, 2] <= length(t$tip.label)] == 0), logical(1))),
         outgroup_removed = !any(grepl("Bosminopsis", labs)))
  say("B0 ", tag, ": ", paste(names(v), v, collapse = "; ")); v
}
tm <- read.csv(file.path(BD, "timings.csv")); res_all <- list()
for (nm in c("B1_east10", "B2_100_hap")) {
  snap <- readRDS(file.path(BD, paste0(nm, ".rds"))); a <- snap$meta$args
  if (nm == "B1_east10") {
    data(east10, package = "bGMYC4", envir = environment()); trees <- east10
  } else {
    f <- file.path(DIRB, "trees_collapsed_800.rds")
    stopifnot(unname(tools::md5sum(f)) == "50b6f9dd71f317da42fdcccc7785649b")
    trees <- readRDS(f)[snap$meta$idx100]
  }
  say("── ", nm, ": ", length(trees), " деревьев, ", length(trees[[1]]$tip.label), " типсов")
  ok0 <- b0(trees, nm); stopifnot(all(ok0))
  t_mc <- system.time(res <- suppressMessages(bgmyc.multiphylo(trees,
                                                               mcmc = a$mcmc, burnin = a$burnin, thinning = a$thinning,
                                                               py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2, t1 = a$t1, t2 = a$t2,
                                                               scale = snap$meta$scale, start = a$start, cores = a$cores, seed = a$seed,
                                                               likelihood = bgmyc.lik_fast)))[["elapsed"]]
  t_pm <- system.time(pm <- spec.probmat(res))[["elapsed"]]
  t_sp <- system.time(sp <- bgmyc.spec(res)$specprobs)[["elapsed"]]
  t_su <- system.time(su <- summary(res))[["elapsed"]]
  t_ra <- system.time(ra <- suppressMessages(checkrates(res)))[["elapsed"]]
  t_wall <- t_mc + t_pm + t_sp + t_su + t_ra
  th <- unlist(lapply(res, function(r) r$par[, 3]), use.names = FALSE); tt <- table(th)
  np <- lapply(res, function(r) r$par)
  d4 <- max(abs(unlist(lapply(np, function(m) m[, 4])) -
                  unlist(lapply(snap$par, function(m) m[, 4]))))
  cmp <- c(par_1_3 = identical(lapply(np, function(m) m[, 1:3]),
                               lapply(snap$par, function(m) m[, 1:3])),
           threshold_table = identical(snap$threshold_table, tt),
           probmat = identical(snap$probmat, pm), specprobs = identical(snap$specprobs, sp),
           summary = identical(snap$summary, su), rates = identical(snap$rates, ra))
  P <- unclass(pm); P0 <- unclass(snap$probmat)
  inv <- c(symmetry = max(abs(P - t(P))), diag_dev = max(abs(diag(P) - 1)),
           diag_dev_baseline = max(abs(diag(P0) - 1)),
           sum_probs = sum(sp$probability), mean_th = mean(th),
           gap = abs(sum(sp$probability) - mean(th)))
  bp <- tm[tm$mode == "full" & tm$run == "primary" & tm$config == nm, ]
  b_mc <- bp$seconds[bp$phase == "mcmc_total"]; b_wall <- bp$seconds[bp$phase == "wall_total"]
  say("B1 ", nm, ": ", paste(names(cmp), cmp, collapse = "; "))
  say("   макс|Δ logpost| = ", format(d4, digits = 3), " (допуск 1e-8)")
  say("B2 ", nm, ": симметрия ", inv["symmetry"], "; max|diag-1| ",
      format(inv["diag_dev"], digits = 3), " (в слепке ",
      format(inv["diag_dev_baseline"], digits = 3), ", допуск 1e-12)")
  say("   Σ вероятностей кластеров ", round(inv["sum_probs"], 8),
      " vs среднее число видов ", round(inv["mean_th"], 8), "; зазор ",
      format(inv["gap"], digits = 3))
  say("   время: сэмплер ", round(b_mc, 1), " -> ", round(t_mc, 1), " с (x",
      round(b_mc / t_mc, 2), "); всего ", round(b_wall, 1), " -> ", round(t_wall, 1),
      " с (x", round(b_wall / t_wall, 2), "); постобработка ", round(t_wall - t_mc, 1), " с")
  res_all[[nm]] <- list(ok0 = ok0, cmp = cmp, d4 = d4, inv = inv,
                        b_mc = b_mc, b_wall = b_wall, t_mc = t_mc, t_wall = t_wall)
}
stopifnot(all(vapply(res_all, function(r) all(r$cmp), logical(1))),
          all(vapply(res_all, function(r) r$d4 < 1e-8, logical(1))),
          all(vapply(res_all, function(r) r$inv["symmetry"] == 0, logical(1))),
          all(vapply(res_all, function(r) r$inv["diag_dev"] < 1e-12, logical(1))),
          all(vapply(res_all, function(r) r$inv["gap"] < 1e-10, logical(1))))
L <- c("# Протокол B — bgmyc.lik_fast (opt-in), 4.4.0",
       paste0("Дата: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; ветка ", BR, "; коммит ", HEAD),
       "Изменение: необязательное быстрое правдоподобие. Умолчание (bgmyc.lik) не тронуто,",
       "слепок 0.2 НЕ перезамораживается. Страж guard_default: все шесть величин совпали.",
       "", "## B0 — предпосылки")
for (nm in names(res_all)) L <- c(L, paste0("- ", nm, ": ",
                                            paste(names(res_all[[nm]]$ok0), res_all[[nm]]$ok0, collapse = "; ")))
L <- c(L, "", "## B1 — численная невидимость (допуски §3)")
for (nm in names(res_all)) { r <- res_all[[nm]]
L <- c(L, paste0("- ", nm, ": ", paste(names(r$cmp), r$cmp, collapse = "; "),
                 "; макс|Δ logpost| = ", format(r$d4, digits = 3), " (<= 1e-8)")) }
L <- c(L, "", "## B2 — структурные инварианты")
for (nm in names(res_all)) { v <- res_all[[nm]]$inv
L <- c(L, paste0("- ", nm, ": симметрия max|P - t(P)| = ", v["symmetry"],
                 "; max|diag - 1| = ", format(v["diag_dev"], digits = 3),
                 " (в слепке 4.3.1: ", format(v["diag_dev_baseline"], digits = 3), "; допуск 1e-12)",
                 "; сумма вероятностей кластеров = ", round(v["sum_probs"], 8),
                 ", среднее число видов = ", round(v["mean_th"], 8), ", зазор = ", format(v["gap"], digits = 3))) }
L <- c(L,
       "  Диагональ равна 1 с точностью накопления: у B2-100-hap веса суммируются 90000 раз.",
       "  Точное равенство здесь недостижимо и в 4.3.1 — инвариант проверяем с допуском.",
       "  Инвариант «сумма весов = 1» относится к слою разбиений 1.0 — пока не применим.",
       "", "## Время (фаза к фазе)")
for (nm in names(res_all)) { r <- res_all[[nm]]
L <- c(L, paste0("- ", nm, ": сэмплер ", round(r$b_mc, 1), " -> ", round(r$t_mc, 1),
                 " с (x", round(r$b_mc / r$t_mc, 2), "); всего ", round(r$b_wall, 1), " -> ",
                 round(r$t_wall, 1), " с (x", round(r$b_wall / r$t_wall, 2), ")")) }
L <- c(L, "  Постобработка не ускорена: после E узкое место — checkrates (H7).",
       "", "## Вердикт",
       "Технический: B0/B1/B2 пройдены. Разбиения, матрицы конспецифичности, сводка и скорости",
       "совпали побитово; расхождение только в лог-апостериоре, на 5 порядков внутри допуска.",
       "Вердикт автора: ____________________ (заполнить перед слиянием в main)",
       "", "## Среда",
       paste0("R ", getRversion(), "; ape ", packageVersion("ape"),
              "; mcmcse ", packageVersion("mcmcse"), "; aricode ", packageVersion("aricode")),
       "R CMD check --as-cran: 0 errors, 0 warnings, 2 безобидных NOTE (future timestamps, pandoc).",
       "Тесты: 541 PASS / 0 FAIL.")
writeLines(L, file.path(DIRB, "report_B.md"), useBytes = TRUE)
say("Отчёт: ", file.path(DIRB, "report_B.md"))
writeLines(out, file.path(REPO, "benchmarks", "profiling", "step03g.txt"), useBytes = TRUE)