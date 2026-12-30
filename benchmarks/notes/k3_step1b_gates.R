## К3 · 1b: гейты прототипа на замороженных par (без MCMC) + выбор cs/wx
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina"); BD <- file.path(REPO, "benchmarks", "baseline")
sys.source(file.path(BN, "checkrates_proto.R"), envir = environment())
E2 <- readRDS(file.path(BM, "local_k3_A_checkrates.rds"))
fx <- readRDS(file.path(BM, "local_k3_fixtures.rds"))
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); LOG$lines <- c(LOG$lines, s) }
say("К3 1b гейты прототипа | ", format(Sys.time()), " | bGMYC4 ", as.character(packageVersion("bGMYC4")))

relmax <- function(B, A) {
  if (!identical(is.na(B), is.na(A))) return(c(abs = Inf, rel = Inf))
  d <- abs(B - A); rel <- d / pmax(abs(A), abs(B)); rel[is.na(rel)] <- 0
  c(abs = max(d, na.rm = TRUE), rel = max(rel, na.rm = TRUE))
}
struct_ok <- function(B, A) identical(class(B), class(A)) && identical(colnames(B), colnames(A)) &&
  identical(dim(B), dim(A)) && identical(is.na(B), is.na(A))

gates <- logical(0)
for (nm in names(fx)) {
  o <- fx[[nm]]$obj; snap <- readRDS(file.path(BD, paste0(nm, ".rds")))
  rA <- suppressMessages(E2$checkrates(o))
  rW <- checkrates_proto(o, "wx"); rC <- checkrates_proto(o, "cs")
  say(nm, ": wx vs cs max rel ", format(relmax(rW, rC)[["rel"]], scientific = TRUE), " (наблюдение)")
  for (v in c("wx", "cs")) {
    rB <- if (v == "wx") rW else rC
    g1 <- struct_ok(rB, rA) && struct_ok(rB, snap[["rates"]])
    mA <- relmax(rB, rA); mS <- relmax(rB, snap[["rates"]])
    g2 <- mA[["rel"]] <= 1e-8; g8 <- mS[["rel"]] <= 1e-8
    gates <- c(gates, g1, g2, g8)
    say("  [", v, "] G1 структура ", g1, " | G2 rel vs A ", format(mA[["rel"]], scientific = TRUE),
        " (", g2, ") | G8 rel vs слепок ", format(mS[["rel"]], scientific = TRUE), " (", g8, ")",
        " | max|d| vs A ", format(mA[["abs"]], scientific = TRUE))
  }
}

## G3-проба: guard pc=0 — независимый оракул, допуск 1e-8, unname() скаляров.
## Урок: [,5] на 1-строчной матрице с colnames несёт имя колонки -> unname(),
## иначе all.equal ловит "names for target but not for current", а не числа.
tr <- east10[[1]]; d <- bgmyc.dataprep(tr)
tp <- which(vapply(d[["n"]], function(z) is.numeric(z) && length(z) == 1 && z >= 1, logical(1)))[1]
nn <- d[["n"]][[tp]]; S <- d[["list.s.nod"]][[tp]]; M <- d[["list.i.mat"]][[tp]]; x <- d[["internod"]]
Mc <- M[seq_len(nn), , drop = FALSE]; ev <- sum(S[seq_len(nn), , drop = FALSE])
lam_oracle <- ev / sum(rep(x, each = nn)[as.vector(Mc) != 0])   # pc=0: знаменатель по ненулевым (i,j)
o0 <- list(tree = tr, par = matrix(c(1, 0, tp, NA_real_), nrow = 1)); class(o0) <- "singlebgmyc"
r_old <- unname(suppressMessages(E2$checkrates(o0))[, 5])
r_wx  <- unname(checkrates_proto(o0, "wx")[, 5])
r_cs  <- unname(checkrates_proto(o0, "cs")[, 5])
relf <- function(a, b) abs(a - b) / pmax(abs(a), abs(b))
g3 <- relf(r_wx, lam_oracle) <= 1e-8 && relf(r_cs, lam_oracle) <= 1e-8 && relf(r_old, lam_oracle) > 0.01
say("G3 guard pc=0 (t=", tp, "): oracle ", format(lam_oracle, digits = 10),
    " | old rel ", format(relf(r_old, lam_oracle), digits = 3),
    " | wx rel ", format(relf(r_wx, lam_oracle), scientific = TRUE),
    " | cs rel ", format(relf(r_cs, lam_oracle), scientific = TRUE), " -> ", g3)

## G4: dat= single identical; dat= multi ошибка
o1 <- fx$B2_MCC_220$obj; d1 <- bgmyc.dataprep(o1[["tree"]])
g4a <- identical(checkrates_proto(o1, "wx"), checkrates_proto(o1, "wx", dat = d1))
g4b <- inherits(try(checkrates_proto(fx$B1_east10$obj, "wx", dat = d1), silent = TRUE), "try-error")
say("G4 dat= single identical ", g4a, " | dat= multi ошибка ", g4b)

## G5: plot.bgmycrates smoke (single + multi) на нулевом устройстве
grDevices::pdf(file = NULL)
g5 <- try({ plot(checkrates_proto(o1, "wx")); plot(checkrates_proto(fx$B1_east10$obj, "wx")); TRUE }, silent = TRUE)
grDevices::dev.off(); g5 <- isTRUE(g5)
say("G5 plot smoke ", g5)

## Лёгкий зонд cs/wx (не формальный тайминг): 3 парных повтора, ротация, gc, прогрев в отброс
say("зонд cs/wx:")
for (nm in c("B1_east10", "B2_MCC_601")) {
  o <- fx[[nm]]$obj
  invisible(checkrates_proto(o, "wx")); invisible(checkrates_proto(o, "cs"))
  tw <- tc <- numeric(3)
  for (k in 1:3) {
    gc()
    if (k %% 2 == 1) {
      tw[k] <- system.time(invisible(checkrates_proto(o, "wx")))[["elapsed"]]
      tc[k] <- system.time(invisible(checkrates_proto(o, "cs")))[["elapsed"]]
    } else {
      tc[k] <- system.time(invisible(checkrates_proto(o, "cs")))[["elapsed"]]
      tw[k] <- system.time(invisible(checkrates_proto(o, "wx")))[["elapsed"]]
    }
  }
  say("  ", nm, ": wx ", round(median(tw), 2), " с | cs ", round(median(tc), 2),
      " с | cs/wx ", round(median(tc) / median(tw), 2))
}

allg <- all(gates) && g3 && g4a && g4b && g5
say("ИТОГ 1b: ", if (allg) "ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ" else "ЕСТЬ КРАСНЫЕ — СТОП")
writeLines(LOG$lines, file.path(BN, "k3_step1b_gates.txt"), useBytes = TRUE)
if (!allg) stop("Гейты прототипа не зелёные — правки пакета не начинаем")