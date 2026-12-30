# 2.2a (фаза B2): перезаморозка ТОЛЬКО summary после починки prior_check.
# Сэмплер/постобработка/convergence не менялись -> par/threshold_table/probmat/
# specprobs/rates/conv/meta копируются побитово. Пересчитываем только summary()
# из замороженных par + accept + priors (без MCMC).
# MCC(single): legacy prior_check обязаны совпасть. Пулы(multi): prior_check добавляется.
REPO <- "C:/GEN/bGMYC4"
BD   <- file.path(REPO, "benchmarks", "baseline")
LOG  <- file.path(BD, "refreeze_2.2a_B2.txt")
options(warnPartialMatchDollar = TRUE)
out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
suppressPackageStartupMessages(library(bGMYC4))
stopifnot(as.character(packageVersion("bGMYC4")) == "4.4.0")
say("Пакет 4.4.0 | Старт: ", format(Sys.time()))

reconstruct <- function(x) {
  a <- x[["meta"]][["args"]]
  Nnode <- length(x[["meta"]][["tip_labels"]]) - 1L
  t2 <- if (is.null(a$t2)) Nnode else a$t2
  pri <- c(py1 = a$py1, py2 = a$py2, pc1 = a$pc1, pc2 = a$pc2, t1 = a$t1, t2 = t2)
  if (is.matrix(x[["par"]])) {                       # MCC: singlebgmyc
    structure(list(par = x[["par"]], accept = x[["summary"]][["accept"]],
                   priors = pri, tree = NULL, mrca = NULL), class = "singlebgmyc")
  } else {                                           # пул: multibgmyc
    pt <- x[["summary"]][["per_tree"]]
    obj <- lapply(seq_along(x[["par"]]), function(i)
      structure(list(par = x[["par"]][[i]],
                     accept = as.numeric(pt[i, c("acc_py","acc_pc","acc_th")]),
                     priors = pri, tree = NULL, mrca = NULL), class = "singlebgmyc"))
    class(obj) <- "multibgmyc"; obj
  }
}
strip_pc <- function(s) { s$prior_check <- NULL; s$prior_check_note <- NULL; s }
leg <- function(z) z[c("contraction","edge_mass","informative")]

process <- function(fname) {
  F <- file.path(BD, fname)
  if (!file.exists(F)) { say("── ", fname, ": НЕТ ФАЙЛА, пропуск"); return(invisible(NULL)) }
  old <- readRDS(F)
  kind <- if (is.matrix(old[["par"]])) "mcc" else "multi"
  say("\n══ ", fname, " (", kind, ") ══")
  new_sum <- summary(reconstruct(old))
  if (kind == "mcc") {
    ok_rest <- identical(strip_pc(old[["summary"]]), strip_pc(new_sum))
    ok_leg  <- identical(lapply(old[["summary"]]$prior_check, leg),
                         lapply(new_sum$prior_check, leg))
    say("  summary без prior_check identical = ", ok_rest, " (ожидаю TRUE)")
    say("  legacy prior_check identical = ", ok_leg, " (ожидаю TRUE)")
    if (!ok_rest || !ok_leg) {
      say(paste(all.equal(strip_pc(old$summary), strip_pc(new_sum)), collapse = "\n"))
      stop("СТОП: summary/legacy дрейф [", fname, "]") }
    say("  contraction py/pc/th: ",
        paste(vapply(new_sum$prior_check, function(z) z$contraction, numeric(1)), collapse = " / "))
  } else {
    ok_rest <- identical(old[["summary"]], strip_pc(new_sum))
    say("  summary без prior_check identical = ", ok_rest, " (ожидаю TRUE)")
    if (!ok_rest) {
      say(paste(all.equal(old$summary, strip_pc(new_sum)), collapse = "\n"))
      stop("СТОП: summary дрейф [", fname, "]") }
  }
  stopifnot(!is.null(new_sum$prior_check),
            setequal(names(new_sum$prior_check), c("py","pc","th")))
  for (nm in names(new_sum$prior_check)) stopifnot(length(new_sum$prior_check[[nm]]) == 9L)
  new <- old; new[["summary"]] <- new_sum
  nm <- setdiff(names(old), "summary")
  ok_untouched <- all(vapply(nm, function(f) identical(old[[f]], new[[f]]), logical(1)))
  say("  нетронутые поля identical = ", ok_untouched, " (ожидаю TRUE)")
  stopifnot(ok_untouched)
  BAK <- file.path(BD, paste0("local_", sub("\\.rds$", "", fname), "_pre2.2a.rds"))
  if (!file.exists(BAK)) file.copy(F, BAK)
  saveRDS(new, F)
  say("  ПЕРЕЗАПИСАН (только summary): ", fname)
}

# Сначала MCC (валидация метода по legacy prior_check), затем пулы.
for (f in c("B2_MCC_220.rds","B2_MCC_601.rds",
            "B2_100_full.rds","B2_100_hap.rds","B2_800_hap.rds")) process(f)
say("\nГОТОВО: ", format(Sys.time()))