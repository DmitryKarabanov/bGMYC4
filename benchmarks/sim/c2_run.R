## ══ 2.0c-iii · Дизайн C2 на Kingman-фикстурах ═══════════════════════════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Новые формы правдоподобия живут только в benchmarks/sim/.
##
## ЗАРАНЕЕ ОБЪЯВЛЕНО (по результату не подгоняется):
##   6 фикстур: S = 20/40/60 x r = 1,2; mcmc 50000 / burnin 5000 / thinning 50
##   V1     ожидательное + Moran  (= текущий пакет)
##   V2     ожидательное + свободные lambda (MCMC)
##   V3     размеченное  + Moran
##   V4     размеченное  + аналитическая маргинализация
##   V2wide V2 с границами приора в 100 раз шире (чувствительность к L)
##   Приор lambda: лог-равномерный на [1e-4/T, 1e4/T]; НЕ подгоняется
##   Ворота этапа 1 -> этап 2: медианное r95(вариант)/r95(V1) >= 1.10 у любого
##   Покрытие на 6 фикстурах НЕ считаем (только на 150 репликах)
##   ESS(t) < 400 -> цепь удлиняется один раз, с записью в лог
##
## ИСТИНА ФИКСТУРЫ (выведено из sim_s1k): py = 1, pc = 1, lambda_y = 1,
##                                        lambda_c = 2 / min_spec
## ══════════════════════════════════════════════════════════════════════════

REPO <- "C:/GEN/bGMYC4"
SD   <- file.path(REPO, "benchmarks", "sim")
ND   <- file.path(REPO, "benchmarks", "notes")
setwd(REPO)
dir.create(ND, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(bGMYC4); library(ape); library(parallel)
})
for (f in c("c2_likelihoods.R", "c2_samplers.R", "c2_prior.R"))
  source(file.path(SD, f), encoding = "UTF-8")
source(file.path(SD, "simulate_k.R"), encoding = "UTF-8")   # чистые определения

## pair_f1 — ДОСЛОВНАЯ копия из simulate.R.
## Сам simulate.R подключать НЕЛЬЗЯ: он исполняет демо-прогон и правит .gitignore.
pair_f1 <- function(a, b) {
  tb <- table(a, b)
  tp <- sum(choose(tb, 2)); pa <- sum(choose(rowSums(tb), 2)); pb <- sum(choose(colSums(tb), 2))
  if (pa == 0 || pb == 0) return(NA_real_)
  pr <- tp / pb; rc <- tp / pa
  if (pr + rc == 0) 0 else 2 * pr * rc / (pr + rc)
}
macro_f1 <- function(tv, est) {
  tb <- table(tv, est)
  mean(vapply(seq_len(nrow(tb)), function(r) {
    cc <- which.max(tb[r, ])
    pr <- tb[r, cc] / sum(tb[, cc]); rc <- tb[r, cc] / sum(tb[r, ])
    if (pr + rc == 0) 0 else 2 * pr * rc / (pr + rc)
  }, numeric(1)))
}
essf <- function(x) {
  if (!requireNamespace("mcmcse", quietly = TRUE)) return(as.numeric(length(x)))
  e <- tryCatch(as.numeric(mcmcse::ess(x)), error = function(e) NA_real_)
  if (length(e) != 1L || !is.finite(e)) NA_real_ else e
}
scal <- function(x) if (length(x) == 1L && is.finite(as.numeric(x))) as.numeric(x) else NA_real_
mx <- function(x) { x <- x[is.finite(x)]; if (length(x)) max(x) else NA_real_ }
mn <- function(x) { x <- x[is.finite(x)]; if (length(x)) min(x) else NA_real_ }
LOG <- file.path(ND, "c2_run.txt")
out <- character(0)
say <- function(...) {
  s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
  writeLines(out, LOG, useBytes = TRUE)
}
say("Среда: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")))
say("Старт: ", format(Sys.time()))

## ── фикстуры: протокол 1.2c без изменений ─────────────────────────────────
tree_ok <- function(tr) {
  n <- ape::Ntip(tr); term <- tr$edge.length[tr$edge[, 2] <= n]
  all(is.finite(tr$edge.length)) && ape::is.ultrametric(tr) && ape::is.binary(tr) &&
    length(term) == n && all(term > 0)
}
make_fixture <- function(S, r) {
  for (k in 0:10) {
    s <- sim_s1k(S, N = 601L, seed = 3000L * S + r + 100000L * k)
    if (tree_ok(s$tree)) return(s)
  }
  stop("Нет пригодной фикстуры S=", S, " r=", r)
}

run3 <- function(d, sc, seed, lik, m = 50000) {
  set.seed(seed)
  c2_sampler3(d, m, m %/% 10, if (m >= 50000) 50 else 10,
              0, 1.5, 0, 2, 2, d$tree$Nnode, sc,
              c2_start(d$tree, 0, 1.5, 0, 2, 2, d$tree$Nnode), lik)
}
tune <- function(tr, sc0, seed) {
  sc <- sc0; sgn <- c(-1, -1, 1); prev <- NULL
  d <- c2_attach(bgmyc.dataprep(tr))
  for (i in 1:6) {
    a <- run3(d, sc, seed, c2_v1, 3000)$accept
    if (!is.null(prev))
      for (k in 1:3) if (abs(a[k] - .30) > abs(prev[k] - .30)) sgn[k] <- -sgn[k]
    prev <- a; sc <- pmax(0.05, sc * exp(sgn * 2 * (a - .30)))
  }
  list(scale = sc, accept = a)
}

SETUP <- file.path(SD, "c2_setup.rds")
tc <- read.csv(file.path(SD, "tune_s1a.csv"))
SC <- list()
for (S in c(20L, 40L, 60L)) {
  f1 <- make_fixture(S, 1L)
  sc0 <- as.numeric(tc[tc$S == S, c("scale1", "scale2", "scale3")])
  z <- tune(f1$tree, sc0, 4000L * S + 1L)
  SC[[as.character(S)]] <- z$scale
  say("Настройка S=", S, ": scale ", paste(round(z$scale, 3), collapse = "/"),
      "; accept ", paste(round(z$accept, 3), collapse = "/"))
}
FIX <- list(); i <- 0L
for (S in c(20L, 40L, 60L)) for (r in 1:2) {
  i <- i + 1L; f <- make_fixture(S, r)
  FIX[[i]] <- list(S = S, r = r, tree = f$tree, truth = f$truth,
                   min_spec = f$diag$min_spec, sc = SC[[as.character(S)]])
}
saveRDS(list(SC = SC, FIX = FIX), SETUP)   # кэш: после сбоя настройку можно не повторять
say("Фикстур: ", length(FIX), "; кэш настройки: ", SETUP)
for (f in FIX)
  say("  S=", f$S, " r=", f$r, ": min_spec=", signif(f$min_spec, 4),
      "; lambda_c истина=", signif(2 / f$min_spec, 4))

## ── одна цепь + метрики ───────────────────────────────────────────────────
one_job <- function(job) {
  z <- data.frame(
    S = job$S, r = job$r, variant = job$variant, ok = FALSE, err = "", trace = "",
    t_mean = NA_real_, t_med = NA_real_, t_sd = NA_real_, t_lo = NA_real_, t_hi = NA_real_,
    py_med = NA_real_, pc_med = NA_real_, lc_med = NA_real_,
    lc_true = 2 / job$min_spec,
    ess_t = NA_real_, ess_py = NA_real_, ess_pc = NA_real_,
    acc1 = NA_real_, acc2 = NA_real_, acc3 = NA_real_, acc4 = NA_real_, acc5 = NA_real_,
    nclust = NA_integer_, n_unique = NA_integer_, exp_vi = NA_real_,
    med_prob = NA_real_, med_exact = NA,
    r50 = NA_real_, r90 = NA_real_, r95 = NA_real_, mass95 = NA_real_,
    lo95 = NA_integer_, hi95 = NA_integer_,
    vi_truth = NA_real_, F1 = NA_real_, macro = NA_real_, ARI = NA_real_, bias = NA_integer_,
    trunc_lo = NA_real_, trunc_hi = NA_real_, ldiff_max = NA_real_, secs = NA_real_,
    stringsAsFactors = FALSE)
  TR <- ""
  tryCatch(withCallingHandlers({
    t0 <- proc.time()[["elapsed"]]
    tr <- job$tree; tv <- job$truth[tr$tip.label]; NN <- tr$Nnode
    wide <- job$variant == "V2wide"
    MM <- if (is.null(job$m)) 50000L else as.integer(job$m)
    BI <- MM %/% 10L; TH <- if (MM >= 50000L) 50L else 10L
    d <- c2_attach(bgmyc.dataprep(tr), decades = if (wide) 10 else 8)
    st3 <- c2_start(tr, 0, 1.5, 0, 2, 2, NN)
    seed <- 4000L * job$S + job$r
    
    if (job$variant %in% c("V2", "V2wide")) {
      m0 <- .c2_meta(d, st3[3], d$.c2cache)
      w0 <- .c2_pow(d, st3[3], m0, st3[1], st3[2])
      st5 <- c(st3, m0$Ey / w0$Expy, m0$Ec / w0$Expc)
      st5[4:5] <- pmin(pmax(st5[4:5], d$.c2L * 1.001), d$.c2U * 0.999)
      set.seed(seed)
      res <- c2_sampler5(d, MM, BI, TH, 0, 1.5, 0, 2, 2, NN,
                         c(job$sc, 30, 30), st5, c2_v2)
      z$lc_med <- median(res$lambda[, 2])
      z$acc4 <- res$accept[4]; z$acc5 <- res$accept[5]
    } else {
      lik <- switch(job$variant, V1 = c2_v1, V3 = c2_v3, V4 = c2_v4)
      res <- run3(d, job$sc, seed, lik, MM)
    }
    
    P <- res$par
    z$t_mean <- mean(P[, 3]); z$t_med <- median(P[, 3]); z$t_sd <- sd(P[, 3])
    q <- quantile(P[, 3], c(.025, .975)); z$t_lo <- q[1]; z$t_hi <- q[2]
    z$py_med <- median(P[, 1]); z$pc_med <- median(P[, 2])
    z$ess_t <- essf(P[, 3]); z$ess_py <- essf(P[, 1]); z$ess_pc <- essf(P[, 2])
    z$acc1 <- res$accept[1]; z$acc2 <- res$accept[2]; z$acc3 <- res$accept[3]
    
    p <- bgmyc.partitions(res); m <- bgmyc.median(p); med <- m$partition
    z$nclust   <- as.integer(m$n_clusters)
    z$n_unique <- as.integer(p$n_unique)
    z$exp_vi   <- scal(m$expected_vi)
    z$med_prob <- scal(m$probability)
    z$med_exact <- isTRUE(m$exact)
    z$r50 <- scal(bgmyc.ball(p, m, 0.50)$radius)
    z$r90 <- scal(bgmyc.ball(p, m, 0.90)$radius)
    b95 <- bgmyc.ball(p, m, 0.95)
    z$r95 <- scal(b95$radius); z$mass95 <- scal(b95$mass)
    if (length(b95$nclust_range) >= 2L) {
      z$lo95 <- as.integer(b95$nclust_range[1]); z$hi95 <- as.integer(b95$nclust_range[2])
    }
    est <- med[names(tv)]
    z$vi_truth <- scal(bGMYC4:::.vi(tv, est))
    z$F1    <- scal(pair_f1(tv, est))
    z$macro <- scal(macro_f1(tv, est))
    z$ARI   <- if (requireNamespace("aricode", quietly = TRUE))
      scal(aricode::ARI(as.integer(factor(tv)), as.integer(factor(est)))) else NA_real_
    z$bias  <- as.integer(m$n_clusters - length(unique(tv)))
    
    ## страж усечения приора и граница ошибки t-only перевзвешивания
    tl <- 0; th <- 1; lm <- 0
    for (i in seq_len(nrow(P))) {
      mm <- .c2_meta(d, P[i, 3], d$.c2cache)
      ww <- .c2_pow(d, P[i, 3], mm, P[i, 1], P[i, 2])
      tl <- max(tl, pgamma(d$.c2L * ww$Expc, mm$Ec), pgamma(d$.c2L * ww$Expy, mm$Ey))
      th <- min(th, pgamma(d$.c2U * ww$Expc, mm$Ec), pgamma(d$.c2U * ww$Expy, mm$Ey))
      lm <- max(lm, abs(.c2_lgdiff(mm$Ey, ww$Expy, d$.c2L, d$.c2U)) +
                  abs(.c2_lgdiff(mm$Ec, ww$Expc, d$.c2L, d$.c2U)))
    }
    z$trunc_lo <- tl; z$trunc_hi <- th; z$ldiff_max <- lm
    
    saveRDS(P, file.path(SD, sprintf("c2_par_S%d_r%d_%s.rds", job$S, job$r, job$variant)))
    z$secs <- proc.time()[["elapsed"]] - t0
    z$ok <- TRUE
  }, error = function(e) {
    TR <<- paste(vapply(sys.calls(), function(x) paste(deparse(x), collapse=" "),
                        character(1)), collapse=" || ")
  }), error = function(e) { z$err <<- conditionMessage(e); z$trace <<- TR })
  z
}

bind_rows_safe <- function(lst) {
  nms <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(d) {
    for (nm in setdiff(nms, names(d))) d[[nm]] <- NA
    d[, nms, drop = FALSE]
  }))
}

## ── пре-флайт воркера (ROADMAP, решение 10) ───────────────────────────────
preflight <- function() {
  cl <- parallel::makeCluster(1L)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(bGMYC4))
    SDw <- "C:/GEN/bGMYC4/benchmarks/sim"
    for (f in c("c2_likelihoods.R", "c2_samplers.R", "c2_prior.R"))
      source(file.path(SDw, f), encoding = "UTF-8")
    c(ver = as.character(packageVersion("bGMYC4")),
      ball       = exists("bgmyc.ball",       mode = "function"),
      median     = exists("bgmyc.median",     mode = "function"),
      partitions = exists("bgmyc.partitions", mode = "function"),
      v4         = exists("c2_v4",            mode = "function"),
      sampler5   = exists("c2_sampler5",      mode = "function"))
  })[[1]]
}
pf <- preflight()
say("Пре-флайт воркера: ", paste(names(pf), pf, collapse = "; "))
stopifnot(pf["ball"] == "TRUE", pf["median"] == "TRUE",
          pf["partitions"] == "TRUE", pf["v4"] == "TRUE", pf["sampler5"] == "TRUE")

## ── дымовой тест: 5 вариантов короткими цепями, ДО параллельного прогона ──
say("Дымовой тест (m=3000, мастер)...")
smoke <- bind_rows_safe(lapply(c("V1", "V2", "V3", "V4", "V2wide"), function(v)
  one_job(c(FIX[[1]], list(variant = v, m = 3000L)))))
for (i in seq_len(nrow(smoke)))
  say("  ", smoke$variant[i], ": ok=", smoke$ok[i],
      if (smoke$ok[i]) paste0("; t_med=", smoke$t_med[i], "; r95=", round(smoke$r95[i], 4))
      else paste0("; ОШИБКА: ", smoke$err[i]))
if (any(!smoke$ok)) stop("Дымовой тест провален — параллельный прогон не запускаем.")
say("Дымовой тест пройден.")

## ── задания ───────────────────────────────────────────────────────────────
jobs <- list(); i <- 0L
for (f in FIX) for (v in c("V1", "V2", "V3", "V4", "V2wide")) {
  i <- i + 1L; jobs[[i]] <- c(f, list(variant = v))
}
say("Цепей: ", length(jobs))

## ── кластер ТОЛЬКО внутри функции ─────────────────────────────────────────
run_parallel <- function(jobs, ncores = 16L, chunk = 15L) {
  cl <- parallel::makeCluster(ncores)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({ library(bGMYC4); library(ape) }); NULL })
  parallel::clusterEvalQ(cl, {
    SDw <- "C:/GEN/bGMYC4/benchmarks/sim"
    for (f in c("c2_likelihoods.R", "c2_samplers.R", "c2_prior.R"))
      source(file.path(SDw, f), encoding = "UTF-8")
    NULL })
  parallel::clusterExport(cl, c("one_job", "run3", "pair_f1", "macro_f1",
                                "essf", "scal", "bind_rows_safe", "SD", "REPO"),
                          envir = globalenv())
  chunks <- split(seq_along(jobs), ceiling(seq_along(jobs) / chunk))
  res_all <- list(); t0 <- Sys.time()
  for (ci in seq_along(chunks)) {
    res_all[[ci]] <- bind_rows_safe(parallel::parLapplyLB(cl, jobs[chunks[[ci]]], one_job))
    df0 <- bind_rows_safe(res_all)
    write.csv(df0, file.path(SD, "c2_run.csv"), row.names = FALSE)
    say("Чанк ", ci, "/", length(chunks), ": готово ", nrow(df0),
        "; ошибок ", sum(!df0$ok), "; прошло ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " мин")
    bad <- df0[!df0$ok, c("S", "r", "variant", "err"), drop = FALSE]
    if (nrow(bad)) for (i in seq_len(nrow(bad)))
      say("  ОШИБКА S=", bad$S[i], " r=", bad$r[i], " ", bad$variant[i], ": ", bad$err[i])
  }
  bind_rows_safe(res_all)
}
df <- run_parallel(jobs)
write.csv(df, file.path(SD, "c2_run.csv"), row.names = FALSE)

## ── сводка ────────────────────────────────────────────────────────────────
VARS <- c("V1", "V2", "V3", "V4", "V2wide")
say("\n── Итоги по вариантам (медианы по фикстурам) ──")
for (v in VARS) {
  s <- df[df$variant == v & df$ok, ]
  if (!nrow(s)) { say(v, ": нет успешных цепей"); next }
  say(v, ": t_med ", round(median(s$t_med), 2),
      "; t_sd ", round(median(s$t_sd), 3),
      "; r95 ", round(median(s$r95), 4),
      "; линий ", round(median(s$nclust), 1),
      "; F1 ", round(median(s$F1), 4),
      "; macro ", round(median(s$macro), 4),
      "; bias ", round(median(s$bias), 1),
      "; ESS_t ", round(median(s$ess_t)),
      "; py ", round(median(s$py_med), 3),
      "; pc ", round(median(s$pc_med), 3))
}

say("\n── ВОРОТА: медианное r95(вариант)/r95(V1), парно по фикстурам ──")
b <- df[df$variant == "V1" & df$ok, c("S", "r", "r95")]; names(b)[3] <- "r95_V1"
gate <- FALSE
for (v in setdiff(VARS, "V1")) {
  s <- df[df$variant == v & df$ok, c("S", "r", "r95")]
  if (!nrow(s)) { say(v, ": нет данных"); next }
  mg <- merge(s, b, by = c("S", "r")); rat <- median(mg$r95 / mg$r95_V1)
  pass <- is.finite(rat) && rat >= 1.10
  gate <- gate || pass
  say(v, ": ", round(rat, 4), "  (", nrow(mg), " пар) ",
      if (pass) ">= 1.10 ПРОХОДИТ" else "< 1.10")
}
say("РЕШЕНИЕ ПО ВОРОТАМ: ",
    if (gate) "идём к 150 репликам (этап 2)" else "отрицательный результат, фиксируем и останавливаемся")

say("\n── Стражи и чувствительность ──")
say("max trunc_lo ", format(mx(df$trunc_lo), digits = 3),
    "; min trunc_hi ", format(mn(df$trunc_hi), digits = 8),
    "; max ldiff ", format(mx(df$ldiff_max), digits = 3))
a <- df[df$variant == "V2"     & df$ok, c("S", "r", "t_med", "r95")]
w <- df[df$variant == "V2wide" & df$ok, c("S", "r", "t_med", "r95")]
if (nrow(a) && nrow(w)) {
  mg <- merge(a, w, by = c("S", "r"), suffixes = c("_4", "_6"))
  say("V2 vs V2wide: медиана |Δt_med| ", round(median(abs(mg$t_med_4 - mg$t_med_6)), 3),
      "; медиана r95(6)/r95(4) ", round(median(mg$r95_6 / mg$r95_4), 4))
}
say("Восстановление параметров (истина py=1, pc=1, lambda_c=2/min_spec):")
for (v in c("V2", "V2wide")) {
  s <- df[df$variant == v & df$ok, ]
  if (nrow(s)) say("  ", v, ": медиана lc_med/lc_true ",
                   round(median(s$lc_med / s$lc_true), 4))
}
say("ESS(t) < 400 у цепей: ", sum(df$ess_t < 400, na.rm = TRUE), " из ", sum(df$ok))
say("Готово: ", format(Sys.time()),
    ". Таблица benchmarks/sim/c2_run.csv; лог benchmarks/notes/c2_run.txt")