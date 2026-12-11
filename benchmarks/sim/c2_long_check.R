## ══ 2.0c-L: проверка удлинённых цепей (200k) против базовых (50k) ══════════
## ПАКЕТ НЕ МЕНЯЕТСЯ. Критерии объявлены ДО прогона 09.12.2026:
##   К1: ESS_t >= 400 на всех 36 цепях 200k
##   К2: строгое продолжение — par200k[1:600,] identical par50k[301:900,]
##       50k:  keep = seq(5050, 50000, 50)  -> 900 выборок
##       200k: keep = seq(20050, 200000, 50) -> 3600 выборок
##       общие итерации 20050..50000 -> 600 выборок
##   К3: ворота r95(V2)/r95(V1) >= 1.10 по тому же правилу; ожидаем медиану 1.00
##   ESS_pc — наблюдение, не ворота (разбиение = f(дерево, t)); адресуется 2.1
## ═══════════════════════════════════════════════════════════════════════════
REPO <- "C:/GEN/bGMYC4"
SD   <- file.path(REPO, "benchmarks", "sim")
ND   <- file.path(REPO, "benchmarks", "notes")
D50  <- file.path(SD, "m50000")
options(warnPartialMatchDollar = TRUE)

LOG <- file.path(ND, "c2_long_check.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.0c-L проверка. Старт: ", format(Sys.time()))
say("R: ", R.version.string, "; bGMYC4 ", as.character(packageVersion("bGMYC4")))

## ── Таблицы ──
f50 <- file.path(D50, "c2_run_m50000.csv"); f200 <- file.path(SD, "c2_run.csv")
stopifnot(file.exists(f50), file.exists(f200))
a <- read.csv(f50,  stringsAsFactors = FALSE)   # 50k
b <- read.csv(f200, stringsAsFactors = FALSE)   # 200k
say("50k: ", nrow(a), " строк; 200k: ", nrow(b), " строк")
stopifnot(nrow(a) == 36L, nrow(b) == 36L, all(a[["ok"]]), all(b[["ok"]]))

key <- function(d) paste0("c2_par_S", as.integer(d[["S"]]), "_r", as.integer(d[["r"]]),
                          "_", d[["variant"]], "_t", as.integer(d[["start"]]), ".rds")
ka <- key(a); kb <- key(b)
stopifnot(!anyDuplicated(ka), !anyDuplicated(kb), setequal(ka, kb))
p50 <- file.path(D50, ka); p200 <- file.path(SD, kb)
miss <- c(p50[!file.exists(p50)], p200[!file.exists(p200)])
if (length(miss)) say("НЕТ ФАЙЛОВ: ", paste(basename(miss), collapse = ", "))

n50  <- vapply(p50,  function(p) if (file.exists(p)) as.integer(nrow(readRDS(p))) else NA_integer_, integer(1))
n200 <- vapply(p200, function(p) if (file.exists(p)) as.integer(nrow(readRDS(p))) else NA_integer_, integer(1))
say("Строк в par 50k: ",  paste(sort(unique(n50)),  collapse = "/"), " (ожидаю 900)")
say("Строк в par 200k: ", paste(sort(unique(n200)), collapse = "/"), " (ожидаю 3600)")

## Целостность: CSV 200k действительно описывает эти par-файлы
tmed_par <- vapply(p200, function(p) if (file.exists(p)) median(readRDS(p)[, 3]) else NA_real_, numeric(1))
say("Сверка CSV↔par: max|t_med(CSV) − median(par[,3])| = ",
    format(max(abs(b[["t_med"]] - tmed_par)), digits = 3), " (ожидаю 0)")

## ── К2 ──
say("\n── К2: par200k[1:600,] identical par50k[301:900,] ──")
ok2 <- rep(NA, length(ka)); dmax <- rep(NA_real_, length(ka))
if (!length(miss) && all(n50 == 900L) && all(n200 == 3600L)) {
  for (i in seq_along(ka)) {
    A <- readRDS(p50[i]); B <- readRDS(p200[i])
    ok2[i]  <- identical(B[1:600, , drop = FALSE], A[301:900, , drop = FALSE])
    dmax[i] <- max(abs(B[1:600, ] - A[301:900, ]))
  }
  say("К2 identical: ", sum(ok2), "/", length(ok2), "; max|Δ| = ", format(max(dmax), digits = 3))
  for (i in which(!ok2)) say("  НЕ совпало: ", ka[i], "; max|Δ| = ", format(dmax[i], digits = 6))
} else say("К2 НЕДОСТУПНА: в m50000 нет 900-строчных par либо файлы отсутствуют.")

## ── Сравнение 50k -> 200k ──
say("\n── Сравнение: r95 / t_med / ESS_t / ESS_pc / U ──")
cols <- c("S","r","variant","start","r95","t_med","ess_t","ess_pc","n_unique","mass95")
m <- merge(a[, cols], b[, cols], by = c("S","r","variant","start"), suffixes = c("_50","_200"))
stopifnot(nrow(m) == 36L)
m[["d_r95"]] <- m[["r95_200"]] - m[["r95_50"]]
m <- m[order(m[["S"]], m[["r"]], m[["variant"]], m[["start"]]), ]
for (i in seq_len(nrow(m))) {
  say("S", m[["S"]][i], " r", m[["r"]][i], " ", m[["variant"]][i], " t", m[["start"]][i],
      ": r95 ", round(m[["r95_50"]][i], 6), " -> ", round(m[["r95_200"]][i], 6),
      " (d=", round(m[["d_r95"]][i], 6), ")",
      "; t_med ", m[["t_med_50"]][i], " -> ", m[["t_med_200"]][i],
      "; ESS_t ", round(m[["ess_t_50"]][i]), " -> ", round(m[["ess_t_200"]][i]),
      "; ESS_pc ", round(m[["ess_pc_50"]][i]), " -> ", round(m[["ess_pc_200"]][i]),
      "; U ", m[["n_unique_50"]][i], " -> ", m[["n_unique_200"]][i])
}
chg <- which(m[["d_r95"]] != 0)
say("r95 изменился у ", length(chg), " цепей из 36; max|Δr95| = ",
    format(max(abs(m[["d_r95"]])), digits = 4))
say("mass95 изменился у ", sum(m[["mass95_50"]] != m[["mass95_200"]]), " цепей")

## ── К1 ──
say("\n── К1: ESS ──")
say("200k: ESS_t<400: ", sum(b[["ess_t"]] < 400), "; ESS_pc<400: ", sum(b[["ess_pc"]] < 400),
    "; t_sd==0: ", sum(b[["t_sd"]] == 0))
say("50k (справка): ESS_t<400: ", sum(a[["ess_t"]] < 400), "; ESS_pc<400: ", sum(a[["ess_pc"]] < 400))
low <- b[b[["ess_t"]] < 400, c("S","r","variant","start","ess_t")]
if (nrow(low)) for (i in seq_len(nrow(low)))
  say("  ФЛАГ ESS_t: S", low[["S"]][i], " r", low[["r"]][i], " ", low[["variant"]][i],
      " t", low[["start"]][i], " = ", round(low[["ess_t"]][i], 1))
say("ESS_t 200k: min ", round(min(b[["ess_t"]])), "; медиана ", round(median(b[["ess_t"]])),
    "; max ", round(max(b[["ess_t"]])), " (потолок n = 3600)")

## ── К3: ворота, правило дословно как в c2_run.R ──
gate_fun <- function(df, tag) {
  s1 <- max(df[["start"]])   # round(Nnode/2) = 300, Nnode = 600 у всех фикстур
  v1 <- df[df[["variant"]] == "V1" & df[["ok"]] & df[["start"]] == s1, c("S","r","r95")]
  names(v1)[3] <- "rV1"; gate <- FALSE; res <- list()
  for (v in c("V2","V2wide")) {
    s <- df[df[["variant"]] == v & df[["ok"]] & df[["start"]] == s1, c("S","r","r95")]
    mg <- merge(s, v1, by = c("S","r"))
    use <- !(mg[["rV1"]] == 0 & mg[["r95"]] == 0)
    rat <- ifelse(mg[["rV1"]][use] == 0, Inf, mg[["r95"]][use] / mg[["rV1"]][use])
    md <- median(rat[is.finite(rat)])
    pass <- any(mg[["rV1"]] == 0 & mg[["r95"]] > 0) || (is.finite(md) && md >= 1.10)
    gate <- gate || pass; res[[v]] <- md
    say(tag, " ", v, ": медиана отношения ", round(md, 4), "; нулевых V1 ", sum(mg[["rV1"]] == 0),
        "; исключено ", sum(!use), "; ", if (pass) "ПРОХОДИТ" else "не проходит")
    for (i in seq_len(nrow(mg)))
      say("    S", mg[["S"]][i], " r", mg[["r"]][i], ": V1 ", round(mg[["rV1"]][i], 6),
          " / ", v, " ", round(mg[["r95"]][i], 6))
  }
  say(tag, " РЕШЕНИЕ: ", if (gate) "ворота пройдены" else "отрицательный результат")
  list(gate = gate, med = res)
}
say("\n── К3: ворота ──")
g50 <- gate_fun(a, "50k "); g200 <- gate_fun(b, "200k")
say("Самопроверка правила: 50k медиана ", round(g50[["med"]][["V2"]], 4),
    " (ожидаю 1); ", if (g50[["gate"]]) "пройдены" else "не пройдены", " (ожидаю не пройдены)")

## ── Стражи и согласие стартов (200k) ──
say("\n── Стражи 200k ──")
say("max trunc_lo ", format(max(b[["trunc_lo"]]), digits = 3),
    "; min trunc_hi ", format(min(b[["trunc_hi"]]), digits = 8))
for (v in c("V1","V2","V2wide")) {
  s <- b[b[["variant"]] == v, c("S","r","start","t_med")]
  s1 <- max(s[["start"]])
  mg <- merge(s[s[["start"]] == s1, ], s[s[["start"]] != s1, ], by = c("S","r"), suffixes = c("_a","_b"))
  dd <- abs(mg[["t_med_a"]] - mg[["t_med_b"]])
  say(v, ": медиана |Δt_med| ", round(median(dd), 3), "; max ", round(max(dd), 3))
}

## ── V2 vs V2wide (200k) ──
say("\n── V2 vs V2wide (200k) ──")
mgw <- merge(b[b[["variant"]] == "V2", ], b[b[["variant"]] == "V2wide", ],
             by = c("S","r","start"), suffixes = c("_v2","_w"))
cc <- c("t_mean","t_med","t_sd","r95","ess_t","ess_pc","n_unique","lc_med","F1","ARI")
same <- vapply(cc, function(cn) isTRUE(all.equal(mgw[[paste0(cn,"_v2")]],
                                                 mgw[[paste0(cn,"_w")]], tolerance = 0)), logical(1))
say("идентичны по: ", paste(cc[same], collapse = ", "))
if (any(!same)) say("различаются по: ", paste(cc[!same], collapse = ", "))

## ── Числа для записи ──
say("\n── ИТОГ: слоты для заметки ──")
say("К1 (ESS_t<400 в 200k): ", sum(b[["ess_t"]] < 400))
say("К2 (identical): ", if (all(is.na(ok2))) "недоступна" else paste0(sum(ok2), "/36"))
say("К3 медиана 200k: V2 ", round(g200[["med"]][["V2"]], 4),
    "; V2wide ", round(g200[["med"]][["V2wide"]], 4),
    "; вердикт: ", if (g200[["gate"]]) "ворота пройдены" else "отрицательный подтверждён")
say("r95 изменился у: ", length(chg), "/36")
say("ESS_pc<400 в 200k: ", sum(b[["ess_pc"]] < 400), " (наблюдение → 2.1)")
say("Готово: ", format(Sys.time()))