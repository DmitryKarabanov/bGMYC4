## ══════════════════════════════════════════════════════════════════
## 0.3 · Шаг 3.3. Лестница кандидатов правдоподобия (пакет НЕ меняется)
##   A  — текущий bgmyc.lik (эталон)      B  — cmpfun(A)            (H6)
##   C  — colSums вместо %*% и t()  (H2)  D  — степени по таблице   (H1+H3)
##   E  — таблица частот + crossprod (H1+H2+H3)   EC — cmpfun(E)
## Запуск ~1 мин. Повторный запуск грузит фикстуру и не зовёт dataprep.
## ══════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"
PD   <- file.path(REPO, "benchmarks", "profiling")
DIRB <- file.path(REPO, "benchmarks", "bosmina")
REBUILD <- FALSE                      # TRUE — пересобрать фикстуру заново
dir.create(PD, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(bGMYC4))
data(east10, package = "bGMYC4")
out <- character(0)
say  <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s) }
sayp <- function(x) say(paste(capture.output(x), collapse = "\n"))

## Фикстура — производные неопубликованных деревьев: держим строго локально
gif <- file.path(REPO, ".gitignore"); gi <- readLines(gif, warn = FALSE)
if (!any(gi == "benchmarks/profiling/*.rds")) {
  writeLines(c(gi, "benchmarks/profiling/*.rds"), gif)
  say("gitignore: добавлено benchmarks/profiling/*.rds")
}

## ── Надёжный таймер ───────────────────────────────────────────────
timeit <- function(f, min_time = 0.25, reps = 3L) {
  N <- 10L
  repeat {
    el <- system.time(for (i in seq_len(N)) f())[["elapsed"]]
    if (el >= min_time || N >= 1e6L) break
    fac <- if (el > 1e-3) min_time / el else 10
    N <- as.integer(min(1e6, max(2 * N, ceiling(N * fac))))
  }
  ts <- replicate(reps, system.time(for (i in seq_len(N)) f())[["elapsed"]] / N)
  c(ms = 1000 * median(ts), N = N, spread = 1000 * (max(ts) - min(ts)))
}

## ── Фикстуры: матрицы нужных порогов ──────────────────────────────
mk_fix <- function(tr, tis, tag) {
  dat <- bGMYC4::bgmyc.dataprep(tr); NN <- tr$Nnode; res <- list()
  for (ti in tis) {
    if (ti < 2L || ti > NN) next
    n <- dat$n[[ti]]
    if (n < 1L) { say("пропуск ", tag, " t", ti, ": n=0"); next }
    mat <- dat$list.i.mat[[ti]]; sn <- dat$list.s.nod[[ti]]
    nl <- vector("list", ti); nl[[ti]] <- n
    ml <- vector("list", ti); ml[[ti]] <- mat
    sl <- vector("list", ti); sl[[ti]] <- sn
    blk <- mat[seq_len(n), , drop = FALSE]
    vc <- sort(unique(as.vector(blk)))
    ic <- match(blk, vc); dim(ic) <- dim(blk)
    cnt <- t(vapply(vc, function(v) colSums(blk == v), numeric(NN)))
    vy <- sort(unique(mat[n + 1, ])); iy <- match(mat[n + 1, ], vy)
    res[[paste0(tag, "_t", ti)]] <- list(
      tag = tag, ti = ti, n = n, NN = NN, x = dat$internod, mat = mat,
      mini = list(n = nl, list.i.mat = ml, list.s.nod = sl, internod = dat$internod),
      vc = vc, ic = ic, cnt = cnt, vy = vy, iy = iy,
      num_c = sum(sn[seq_len(n), , drop = FALSE]), num_y = sum(sn[n + 1, ]))
  }
  res
}
ff <- file.path(PD, "fixture_03.rds")
if (file.exists(ff) && !REBUILD) {
  FX <- readRDS(ff); say("Фикстура загружена: ", paste(names(FX), collapse = ", "))
} else {
  e200 <- ape::keep.tip(east10[[1]], east10[[1]]$tip.label[1:200])
  FX <- c(mk_fix(e200, c(20L, 100L), "east10_200"),
          mk_fix(readRDS(file.path(DIRB, "mcc_collapsed.rds")), c(20L, 40L), "bosmina220"),
          mk_fix(readRDS(file.path(DIRB, "mcc_full.rds")),      c(20L, 300L), "bosmina601"))
  saveRDS(FX, ff)
  say("Фикстура собрана: ", paste(names(FX), collapse = ", "),
      " (", round(file.size(ff) / 1e6, 2), " МБ)")
}

## ── Кандидаты: все имеют вид function(par, fx), par = c(py, pc, t) ─
lik_pkg <- bGMYC4::bgmyc.lik          # связываем один раз, без `::` в горячем пути
likA <- function(par, fx) lik_pkg(par, fx$mini)

likC <- function(par, fx) {
  n <- fx$n; mat <- fx$mat; x <- fx$x
  mp <- mat^c(rep(par[2], n), par[1])
  mp[mat == 0] <- 0
  last <- mp[n + 1, ]
  cs <- colSums(mp) - last
  dc <- sum(cs * x); dy <- sum(last * x)
  if (dc <= 0 || dy <= 0) return(-Inf)
  b <- (fx$num_c / dc) * cs + (fx$num_y / dy) * last
  if (any(b <= 0)) return(-Inf)
  o <- sum(log(b) - b * x); if (!is.finite(o)) return(-Inf); o
}

likD <- function(par, fx) {
  n <- fx$n; x <- fx$x
  pvc <- fx$vc^par[2]; pvc[fx$vc == 0] <- 0
  pvy <- fx$vy^par[1]; pvy[fx$vy == 0] <- 0
  mp <- rbind(matrix(pvc[fx$ic], nrow = n), pvy[fx$iy])
  dc <- sum(mp[seq_len(n), , drop = FALSE] %*% x)
  dy <- sum(mp[n + 1, ] %*% x)
  if (dc <= 0 || dy <= 0) return(-Inf)
  lam <- c(rep(fx$num_c / dc, n), fx$num_y / dy)
  b <- as.numeric(t(mp) %*% lam)
  if (any(b <= 0)) return(-Inf)
  o <- sum(log(b) - b * x); if (!is.finite(o)) return(-Inf); o
}

likE <- function(par, fx) {
  pvc <- fx$vc^par[2]; pvc[fx$vc == 0] <- 0
  pvy <- fx$vy^par[1]; pvy[fx$vy == 0] <- 0
  cs <- as.numeric(crossprod(fx$cnt, pvc)); last <- pvy[fx$iy]; x <- fx$x
  dc <- sum(cs * x); dy <- sum(last * x)
  if (dc <= 0 || dy <= 0) return(-Inf)
  b <- (fx$num_c / dc) * cs + (fx$num_y / dy) * last
  if (any(b <= 0)) return(-Inf)
  o <- sum(log(b) - b * x); if (!is.finite(o)) return(-Inf); o
}

likB  <- compiler::cmpfun(likA)
likEC <- compiler::cmpfun(likE)
CAND  <- list(A = likA, B = likB, C = likC, D = likD, E = likE, EC = likEC)

## ── Замеры + проверка расхождения чисел ───────────────────────────
say("R_ENABLE_JIT = ", Sys.getenv("R_ENABLE_JIT", "(не задана; по умолчанию 3)"))
say("typeof(body(lik_pkg)) = ", typeof(body(lik_pkg)),
    "; typeof(body(likB)) = ", typeof(body(likB)),
    "  (тип тела — ненадёжный тест; вердикт по времени)")

grid <- expand.grid(py = c(0.001, 0.05, 0.3, 0.8, 1.4),
                    pc = c(0.76, 1.0, 1.5, 2.0))
rows <- list(); k <- 0
for (nm in names(FX)) {
  fx <- FX[[nm]]; par0 <- c(0.3, 1.0, fx$ti)
  ref <- vapply(seq_len(nrow(grid)), function(i)
    likA(c(grid$py[i], grid$pc[i], fx$ti), fx), numeric(1))
  tA <- unname(timeit(function() likA(par0, fx))["ms"])
  say("── ", nm, ": n=", fx$n, " строк=", fx$n + 1, " столбцов=", fx$NN,
      " плотность=", round(mean(fx$mat != 0), 3), " уникальных значений=", length(fx$vc))
  for (cn in names(CAND)) {
    f <- CAND[[cn]]
    v <- vapply(seq_len(nrow(grid)), function(i)
      f(c(grid$py[i], grid$pc[i], fx$ti), fx), numeric(1))
    fin  <- is.finite(ref) & is.finite(v)
    dabs <- if (any(fin)) max(abs(v[fin] - ref[fin])) else 0
    drel <- if (any(fin)) max(abs(v[fin] - ref[fin]) / pmax(1, abs(ref[fin]))) else 0
    okinf <- identical(is.finite(v), is.finite(ref))
    tt <- timeit(function() f(par0, fx))
    k <- k + 1
    rows[[k]] <- data.frame(fixture = nm, cand = cn,
                            ms = unname(tt["ms"]), spread = unname(tt["spread"]), N = unname(tt["N"]),
                            speedup = tA / unname(tt["ms"]), max_abs_diff = dabs, max_rel_diff = drel,
                            inf_pattern_ok = okinf)
    say("   ", format(cn, width = 2), ": ", sprintf("%8.4f", tt["ms"]), " мс",
        "  x", sprintf("%5.2f", tA / unname(tt["ms"])),
        "  разброс ", sprintf("%.4f", tt["spread"]),
        "  макс|Δ| ", format(dabs, digits = 3),
        if (!okinf) "  !! разный шаблон -Inf" else "")
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(PD, "candidates_03.csv"), row.names = FALSE)
say("── Сводка ──")
sayp(print(res[, c("fixture","cand","ms","spread","speedup","max_abs_diff")],
           row.names = FALSE, digits = 4))

g <- file.path(PD, "timings_03.csv")
if (file.exists(g)) {
  gg <- read.csv(g)
  say("── Стоимость вызова lik по порогам (из шага 3.1) ──")
  sayp(print(gg[!is.na(gg$frac), c("tree","threshold","n_species","density","t_lik_ms")],
             row.names = FALSE, digits = 4))
}
say("Сохранено: candidates_03.csv, step03c.txt, fixture_03.rds")
writeLines(out, file.path(PD, "step03c.txt"), useBytes = TRUE)