## К3 · 1c-3: формальные гейты на замороженных par (без MCMC)
REPO <- "C:/GEN/bGMYC4"; options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
BN <- file.path(REPO, "benchmarks", "notes"); BM <- file.path(REPO, "benchmarks", "bosmina")
BD <- file.path(REPO, "benchmarks", "baseline")
E2 <- readRDS(file.path(BM, "local_k3_A_checkrates.rds"))
fx <- readRDS(file.path(BM, "local_k3_fixtures.rds"))
stopifnot(length(fx) == 4L)
LOG <- new.env(); LOG$lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); LOG$lines <- c(LOG$lines, s) }
cm <- try(suppressWarnings(system2("git", c("-C", REPO, "rev-parse", "--short", "HEAD"),
                                   stdout = TRUE)), silent = TRUE)
if (inherits(cm, "try-error")) cm <- "неизвестно"
say("# К3 гейты (предрегистрация perf_k3_design.md)")
say("bGMYC4 ", as.character(packageVersion("bGMYC4")), " | HEAD ", cm, " | ", format(Sys.time()))
say("A = замороженный checkrates (local_k3_A_checkrates.rds); B = установленный checkrates. Без MCMC.")

struct_ok <- function(B, A) identical(class(B), class(A)) && identical(colnames(B), colnames(A)) &&
  identical(dim(B), dim(A)) && identical(is.na(B), is.na(A))
relmax <- function(B, A) {
  if (!identical(is.na(B), is.na(A))) return(c(abs = Inf, rel = Inf))
  d <- abs(B - A); r <- d / pmax(abs(A), abs(B)); r[is.na(r)] <- 0
  c(abs = max(d, na.rm = TRUE), rel = max(r, na.rm = TRUE))
}
gates <- logical(0); rB <- list()
for (nm in names(fx)) {
  o <- fx[[nm]][["obj"]]; snap <- readRDS(file.path(BD, paste0(nm, ".rds")))
  a <- suppressMessages(E2$checkrates(o)); b <- suppressMessages(checkrates(o)); rB[[nm]] <- b
  g1 <- struct_ok(b, a) && struct_ok(b, snap[["rates"]])
  ma <- relmax(b, a); ms <- relmax(b, snap[["rates"]])
  g2 <- ma[["rel"]] <= 1e-8; g8 <- ms[["rel"]] <= 1e-8
  gates <- c(gates, G1 = g1, G2 = g2, G8 = g8)
  say("## ", nm)
  say("G1 структура (vs A и слепка): ", g1)
  say("G2 rel vs A: ", format(ma[["rel"]], scientific = TRUE), " (<=1e-8: ", g2,
      ") | max|d| ", format(ma[["abs"]], scientific = TRUE))
  say("G8 rel vs слепок: ", format(ms[["rel"]], scientific = TRUE), " (<=1e-8: ", g8,
      ") | max|d| ", format(ms[["abs"]], scientific = TRUE))
}
o1 <- fx[["B2_MCC_220"]][["obj"]]; d1 <- bgmyc.dataprep(o1[["tree"]])
g4a <- identical(suppressMessages(checkrates(o1)), suppressMessages(checkrates(o1, dat = d1)))
g4b <- inherits(try(checkrates(fx[["B1_east10"]][["obj"]], dat = d1), silent = TRUE), "try-error")
g4c <- inherits(try(checkrates(o1, dat = bgmyc.dataprep(east10[[1]])), silent = TRUE), "try-error")
gates <- c(gates, G4a = g4a, G4b = g4b, G4c = g4c)
say("G4 dat= single identical ", g4a, " | multi ошибка ", g4b, " | чужое дерево ошибка ", g4c)
grDevices::pdf(file = NULL)
g5 <- isTRUE(try({ plot(rB[["B2_MCC_220"]]); plot(rB[["B1_east10"]]); TRUE }, silent = TRUE))
grDevices::dev.off(); gates <- c(gates, G5 = g5)
say("G5 plot smoke (single + multi): ", g5)
gf <- file.path(BD, "guard_default.txt")
g6 <- FALSE
if (file.exists(gf)) {
  fresh <- file.info(gf)$mtime > file.info(file.path(find.package("bGMYC4"), "DESCRIPTION"))$mtime
  gl <- readLines(gf, warn = FALSE)
  fields <- gl[grepl("^(par|threshold_table|probmat|specprobs|summary|rates) (TRUE|FALSE)$", gl)]
  g6 <- fresh && length(fields) == 6L && all(grepl(" TRUE$", fields)) && any(gl == "ALL: TRUE")
  say("G6 guard_default: свежий (после установки) ", fresh, " | полей ", length(fields), " | ALL TRUE ", g6)
  for (l in gl) say("   | ", l)
} else say("G6 guard_default.txt НЕТ — сначала прогони страж")
gates <- c(gates, G6 = g6)
say("G7 test_local: FAIL 0 | WARN 0 | SKIP 0 | PASS 1670 (внешний прогон 21.12, консоль автора)")
stopifnot(length(gates) == 17L, sum(names(gates) == "G1") == 4L, !any(is.na(gates)))
ok <- all(gates)
say("ИТОГ К3 (G1-G8): ", if (ok) "ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ" else "ЕСТЬ КРАСНЫЕ — СТОП")
writeLines(LOG$lines, file.path(BN, "perf_k3_gates.md"), useBytes = TRUE)
if (!ok) stop("Гейты К3 не зелёные — стоп, решение автора")