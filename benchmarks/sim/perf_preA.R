## K1a-A шаг A0: эталонные dataprep ДО правки (пакет не меняем)
options(warnPartialMatchDollar = TRUE)
suppressPackageStartupMessages(library(bGMYC4))
SD <- "C:/GEN/bGMYC4/benchmarks/sim"
source(file.path(SD, "fixture_lib.R"))
data(east10, package = "bGMYC4")
tr_s40 <- get_tree(unwrap_chains(readRDS(file.path(SD, "m21e", "chains_S40_r2.rds"))))

refs <- list(east10_1 = bgmyc.dataprep(east10[[1]]),
             s40_r2   = bgmyc.dataprep(tr_s40))
tm <- system.time(d <- bgmyc.dataprep(tr_s40))[["elapsed"]]
cat("s40_r2 dataprep:", round(tm, 3), "s | size:", format(object.size(d), units = "MB"), "\n")

sha <- tryCatch(system2("git", c("-C", "C:/GEN/bGMYC4", "rev-parse", "--short", "HEAD"),
                        stdout = TRUE), error = function(e) NA_character_)
saveRDS(list(refs = refs, t_s40 = tm,
             package_version = as.character(packageVersion("bGMYC4")), commit = sha),
        file.path(SD, "local_ref_dataprep_preA.rds"))
cat("Сохранено: local_ref_dataprep_preA.rds\n")
