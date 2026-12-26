## ══ benchmarks/sim/ps_lib.R ══════════════════════════════════════════════════
## К5 (κ-fast): общий построитель сегментов/алфавита + быстрый per-species
## профильный likelihood. ТОЛЬКО benchmarks — код пакета не меняется.
##
## Оракул передаётся ЯВНО (oracle): единственная копия rates_ps/lik_ps живёт в
## 2.4.e1.R (parse, см. notes/k5_step0_audit.R) либо в sim/local_k5_A_lik_ps.rds.
##
## Guards дословно как в rates_ps/lik_ps: per-species any(Dc<=0), Dy<=0, 0^0,
## any(b<=0), неконечность, границы t. Меняется только порядок суммирования.
##
## УРОК (ред.2, 22.12): rowsum здесь НЕ используем. Семантика пустых уровней
## фактора и порядок строк при reorder=TRUE не гарантированы для нашей задачи:
## пустые уровни дают короткую выдачу (NA при добивке), а лексикографический
## порядок уровней "1".."n" тихо переставляет виды. Вместо этого — статические
## карты + cumsum/tabulate/diff: длины и порядок заданы построением.
##
## Опции (benchmarks, не пакет): bgmyc.ps_fast / bgmyc.ps_table_max / bgmyc.ps_mem_max.
## На верхнем уровне только определения.

.PS_TABLE_MAX <- 64 * 1024^2
.PS_MEM_MAX   <- 1024 * 1024^2

.ps_on <- function() isTRUE(as.logical(getOption("bgmyc.ps_fast", TRUE))[1L])
.ps_num <- function(nm, def) {
  v <- suppressWarnings(as.numeric(getOption(nm, def))[1L])
  if (is.na(v) || v <= 0) def else v
}
.ps_table_max <- function() .ps_num("bgmyc.ps_table_max", .PS_TABLE_MAX)
.ps_mem_max   <- function() .ps_num("bgmyc.ps_mem_max",   .PS_MEM_MAX)

## Сегменты постоянства ненулевых значений строки (строка неубывающая).
.ps_segments <- function(row) {
  NN <- length(row)
  d <- which(diff(row) != 0)
  st <- c(1L, d + 1L); en <- c(d, NN)
  vals <- row[st]
  keep <- vals != 0
  list(start = st[keep], end = en[keep], val = vals[keep])
}

## Статика порога. FALSE = порог не годится (n<1, пусто, таблица выше потолка).
.ps_build <- function(data, ti) {
  n <- data$n[[ti]]
  if (is.null(n) || n < 1L) return(FALSE)
  mat <- data$list.i.mat[[ti]]
  sv  <- data$list.s.nod[[ti]]
  x   <- data$internod
  NN  <- ncol(mat)
  blk <- mat[seq_len(n), , drop = FALSE]
  vc  <- sort(unique(as.vector(blk)))
  segs <- vector("list", n)
  for (j in seq_len(n)) segs[[j]] <- .ps_segments(blk[j, ])
  starts <- as.integer(unlist(lapply(segs, function(s) s$start), use.names = FALSE))
  ends   <- as.integer(unlist(lapply(segs, function(s) s$end),   use.names = FALSE))
  vals   <- as.numeric(unlist(lapply(segs, function(s) s$val),   use.names = FALSE))
  sp     <- as.integer(unlist(lapply(seq_len(n),
                                     function(j) rep.int(j, length(segs[[j]]$start))), use.names = FALSE))
  S <- length(starts)
  if (!S) return(FALSE)
  
  ## Ред.3: суммы ожиданий по сегменту — прямым суммированием (не разностью cumsum(x)).
  wx_seg <- vapply(seq_len(S), function(k) sum(x[starts[k]:ends[k]]), numeric(1))
  
  ## Ред.4: Dc по видам — прямым суммированием. Разность cumsum(w) теряла малые виды:
  ## на MCC-601 диапазон Dc 2.96e7 (max 1.06e7, min 0.358) ⇒ rel 3.9e-9 в Dc и lc,
  ## 4.3e-11 в b (k5_num_diag2.txt). Прямая сумма даёт 1.6e-15. Индексы статичны.
  idx <- unname(split(seq_len(S), factor(sp, levels = seq_len(n))))
  
  ## b: разностный массив (измеренно чист, 6.1e-16) — раскладываем заранее.
  g     <- c(starts, ends + 1L)
  dord  <- order(g)
  dsrc  <- c(seq_len(S), seq_len(S))[dord]
  dsign <- c(rep(1, S), rep(-1, S))[dord]
  gs    <- g[dord]
  upos  <- unique(gs)
  dlast <- cumsum(tabulate(match(gs, upos), nbins = length(upos)))
  dmap  <- cumsum(tabulate(upos, nbins = NN)) + 1L
  
  yrow <- mat[n + 1L, ]
  vy <- sort(unique(yrow)); iy <- match(yrow, vy)
  wx_y <- as.numeric(vapply(split(x, factor(iy, levels = seq_along(vy))), sum, numeric(1)))
  
  stopifnot(length(dmap) == NN, length(idx) == n,
            length(wx_y) == length(vy), length(wx_seg) == S)
  tb <- list(n = as.integer(n), NN = as.integer(NN), vc = vc, vy = vy, iy = iy,
             start = starts, end = ends, vidx = match(vals, vc), sp = sp,
             idx = idx, dsrc = dsrc, dsign = dsign, dlast = dlast, dmap = dmap,
             wx_seg = wx_seg, wx_y = wx_y,
             Ec = as.numeric(rowSums(sv[seq_len(n), , drop = FALSE])),
             Ey = sum(sv[n + 1L, ]),
             num_c = sum(sv[seq_len(n), , drop = FALSE]),
             num_y = sum(sv[n + 1L, ]))
  tb$bytes <- as.numeric(utils::object.size(tb))
  if (tb$bytes > .ps_table_max()) return(FALSE)
  tb
}

.ps_meta <- function(cache) {
  m <- get0(".meta", cache, inherits = FALSE)
  if (is.null(m)) {
    m <- new.env(parent = emptyenv())
    m$bytes <- 0; m$built <- 0L; m$fb <- 0L; m$hit <- 0L
    assign(".meta", m, envir = cache)
  }
  m
}
.ps_tab <- function(data, ti, cache) {
  key <- as.character(ti)
  tb <- get0(key, envir = cache, inherits = FALSE)
  m <- .ps_meta(cache)
  if (!is.null(tb)) { m$hit <- m$hit + 1L; return(tb) }
  tb <- .ps_build(data, ti)
  if (isFALSE(tb)) { assign(key, FALSE, envir = cache); m$fb <- m$fb + 1L; return(FALSE) }
  if (m$bytes + tb$bytes > .ps_mem_max()) { m$fb <- m$fb + 1L; return(FALSE) }  # транзиентный
  assign(key, tb, envir = cache)
  m$bytes <- m$bytes + tb$bytes; m$built <- m$built + 1L
  tb
}

lik_ps_fast <- function(params, data, kappa, cache = NULL, oracle) {
  ti <- as.integer(params[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(-Inf)
  if (!.ps_on()) return(oracle(params, data, kappa))
  tb <- if (is.null(cache)) .ps_build(data, ti) else .ps_tab(data, ti, cache)
  if (isFALSE(tb)) return(oracle(params, data, kappa))
  pvc <- tb$vc^params[2]; pvc[tb$vc == 0] <- 0
  pvy <- tb$vy^params[1]; pvy[tb$vy == 0] <- 0
  w  <- pvc[tb$vidx] * tb$wx_seg
  Dc <- vapply(tb$idx, function(ii) sum(w[ii]), numeric(1))   # ред.4: без вычитания
  Dy <- sum(tb$wx_y * pvy)
  if (Dy <= 0 || any(Dc <= 0)) return(-Inf)
  l0 <- sum(tb$Ec) / sum(Dc)
  lc <- if (!is.finite(kappa)) rep(l0, tb$n) else (kappa + tb$Ec) / (kappa / l0 + Dc)
  w2 <- lc[tb$sp] * pvc[tb$vidx]
  v  <- tb$dsign * w2[tb$dsrc]
  b  <- c(0, cumsum(v)[tb$dlast])[tb$dmap] + (tb$Ey / Dy) * pvy[tb$iy]
  if (any(b <= 0)) return(-Inf)
  out <- sum(log(b) - b * data$internod)
  if (is.finite(out)) out else -Inf
}

## Фабрика замыкания: кэш в замыкании (не в data), страж отпечатка дерева.
ps_lik <- function(kappa, oracle) {
  stopifnot(is.function(oracle), is.numeric(kappa), length(kappa) == 1L, !is.na(kappa))
  force(kappa); force(oracle)
  cache <- new.env(parent = emptyenv())
  stat <- new.env(parent = emptyenv()); stat$rebuild <- 0L
  fp <- NULL
  function(params, data) {
    tr <- data$tree
    f <- c(length(tr$tip.label), tr$Nnode, sum(tr$edge.length))
    if (is.null(fp)) {
      fp <<- f
    } else if (f[1] != fp[1] || f[2] != fp[2] || f[3] != fp[3]) {
      ks <- ls(cache, all.names = FALSE)
      if (length(ks)) rm(list = ks, envir = cache)
      m <- .ps_meta(cache); m$bytes <- 0
      stat$rebuild <- stat$rebuild + 1L
      fp <<- f
    }
    lik_ps_fast(params, data, kappa, cache = cache, oracle = oracle)
  }
}

.ps_reconstruct <- function(tb) {
  R <- matrix(0, nrow = tb$n, ncol = tb$NN)
  for (k in seq_along(tb$start)) R[tb$sp[k], tb$start[k]:tb$end[k]] <- tb$vc[tb$vidx[k]]
  R
}

ps_stat <- function(f) {
  e <- environment(f)
  m <- get0(".meta", e$cache, inherits = FALSE)
  list(rebuild = e$stat$rebuild,
       bytes = if (is.null(m)) 0 else m$bytes,
       built = if (is.null(m)) 0L else m$built,
       fb    = if (is.null(m)) 0L else m$fb,
       hit   = if (is.null(m)) 0L else m$hit,
       tables = length(ls(e$cache, all.names = FALSE)))
}

## Диагностический двойник lik_ps_fast: возвращает b (как rates_ps), без guard any(b<=0).
## ТОЛЬКО для гейтов/отчётов. Вычисления дословно те же; синхронность с lik_ps_fast
## проверяется гейтом G1_twin (identical logL). При негодном пороге возвращает NULL.
ps_rates <- function(params, data, kappa, cache = NULL) {
  ti <- as.integer(params[3])
  if (is.na(ti) || ti < 2 || ti > length(data$n)) return(NULL)
  tb <- if (is.null(cache)) .ps_build(data, ti) else .ps_tab(data, ti, cache)
  if (isFALSE(tb)) return(NULL)
  pvc <- tb$vc^params[2]; pvc[tb$vc == 0] <- 0
  pvy <- tb$vy^params[1]; pvy[tb$vy == 0] <- 0
  w  <- pvc[tb$vidx] * tb$wx_seg
  Dc <- vapply(tb$idx, function(ii) sum(w[ii]), numeric(1))
  Dy <- sum(tb$wx_y * pvy)
  if (Dy <= 0 || any(Dc <= 0)) return(NULL)
  l0 <- sum(tb$Ec) / sum(Dc)
  lc <- if (!is.finite(kappa)) rep(l0, tb$n) else (kappa + tb$Ec) / (kappa / l0 + Dc)
  w2 <- lc[tb$sp] * pvc[tb$vidx]
  v  <- tb$dsign * w2[tb$dsrc]
  b  <- c(0, cumsum(v)[tb$dlast])[tb$dmap] + (tb$Ey / Dy) * pvy[tb$iy]
  list(b = b, x = data$internod, Dc = Dc, Dy = Dy, lc = lc, l0 = l0,
       pvc = pvc, pvy = pvy, w = w)
}