## 2.1a: конвенции posterior для Rhat. ПАКЕТ НЕ МЕНЯЕТСЯ.
REPO <- "C:/GEN/bGMYC4"; ND <- file.path(REPO, "benchmarks", "notes")
options(warnPartialMatchDollar = TRUE)
stopifnot(requireNamespace("posterior", quietly = TRUE))
stopifnot(exists(".ess_basic", envir = asNamespace("bGMYC4")))  # нужна установленная fast-lik
LOG <- file.path(ND, "ess_probe6.txt"); out <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); out <<- c(out, s)
writeLines(out, LOG, useBytes = TRUE) }
say("2.1a конвенции. Старт: ", format(Sys.time()))
say("posterior ", as.character(packageVersion("posterior")), " (ожидаю 1.8.1); bGMYC4 ",
    as.character(packageVersion("bGMYC4")), " (ожидаю 4.4.0)")
dump <- function(nm) { say("\n=== ", nm, " ===")
  for (l in capture.output(print(getFromNamespace(nm, "posterior")))) say(l) }
for (nm in c("fold_draws", "should_return_NA", "is_constant", "rhat.default",
             "rhat_basic.default", "ess_bulk.default", "ess_tail.default")) dump(nm)
say("\n=== краевые случаи: posterior против нашего .ess_basic ===")
edge <- function(label, x) {
  p <- tryCatch(posterior::ess_basic(x), error = function(e) paste("ERROR:", conditionMessage(e)))
  o <- tryCatch(bGMYC4:::.ess_basic(x),  error = function(e) paste("ERROR:", conditionMessage(e)))
  say(label, ": posterior=", format(p), " | ours=", format(o)) }
set.seed(42)
edge("чистый iid 200", rnorm(200))
edge("один NA",  c(rnorm(199), NA))
edge("один Inf", c(rnorm(199), Inf))
edge("константа", rep(1, 200))
edge("почти-константа (отн. разброс < eps)", c(rep(1e10, 199), 1e10 + 1e-6))
say("fold чётный 1:10: ", paste(posterior:::fold_draws(1:10), collapse = " "))
say("fold нечётный 1:9: ", paste(posterior:::fold_draws(1:9), collapse = " "))
say("\n=== якоря Rhat для тестов 2.1b ===")
set.seed(7); M <- cbind(rnorm(500), rnorm(500) + 0.3)
say("rhat(M)=", format(posterior::rhat(M), digits = 10),
    "; rhat_basic(M)=", format(posterior::rhat_basic(M), digits = 10))
say("rhat(binary .3)=", format(posterior::rhat(rbinom(2000, 1, .3)), digits = 10))
say("Готово: ", format(Sys.time()))

