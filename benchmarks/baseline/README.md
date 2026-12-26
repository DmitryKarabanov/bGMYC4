# Паспорт среды эталонного слепка 0.2 (bGMYC4)
Сгенерирован: 2026-12-11 12:28:26 (Europe/Moscow)
Коммит: daeaeefbc2b1d034ba870258f825c5f380fcb1fd
R: R version 4.5.1 (2025-06-13 ucrt); RNGkind: Mersenne-Twister / Inversion / Rejection
Подпотоки: L'Ecuyer-CMRG, seed 42, nextRNGStream на индекс дерева (внутри multiphylo/chains).
ОС: Windows 11 x64 build 26100 (Sys.info() на Windows 11 занижает до «10»).
Ядер: 32; воркеров: 16.
bGMYC4 4.4.0 (CRAN; код == репозиторий, сверено 01.12.2026); ape 5.8.1; aricode 1.1.0; renv 1.3.1
BLAS: встроенный эталонный R (extSoftVersion()["BLAS"] = ""); LAPACK 3.12.1

## Конфигурации и точные scale
B1_east10: 3.410213417155656 / 4.273916906120883 / 10.818436474120736
601 (B2-MCC, B2-100-full): 1.0007751753063707 / 62.128037815637931 / 10.818436474120743
220 (B2-MCC, B2-100-hap, B2-800-hap): 3.1250226828681691 / 6.5613566085664425 / 13.780461556085907
IDX100 = round(seq(1, 800, length.out = 100)): 1,9,17,25,33,41,49,57,66,74,82,90,98,106,114,122,130,138,146,154,162,170,179,187,195,203,211,219,227,235,243,251,259,267,275,283,292,300,308,316,324,332,340,348,356,364,372,380,388,396,405,413,421,429,437,445,453,461,469,477,485,493,501,509,518,526,534,542,550,558,566,574,582,590,598,606,614,622,631,639,647,655,663,671,679,687,695,703,711,719,727,735,744,752,760,768,776,784,792,800
Отжиг Bosmina: индексы 202–1001 исходного файла (800 деревьев); поднабор 100 — IDX100, общий для full и hap.
B2-MCC: усыновлены прогоны 0.7b (4 цепи × 50000, seed 42, cores 4, dispersed), проверка перепрогоном.

## Метод замера времени
prep_dry — холостой прогон multiphylo с пустым сэмплером (подготовка данных + накладные расходы кластера);
sampler_est = mcmc_total − prep_dry (оценка); wall_total = mcmc_total + постобработка.
Слепки не содержат дат и хешей коммита — они живут здесь и в timings.csv.

## Контрольные суммы входов
c94460f6cf91831e395aeb4c9c3ff8cb  C:/GEN/bosmina_data/Bosmina.fasta
e7d75a9063862b8ec0bd1219cf815e7a  C:/GEN/bosmina_data/Bosmina.tree
ebebabb1b324eee071a7ac3d8ddfe635  C:/GEN/bosmina_data/Bosmina.trees
0b35d8cbae9d92199ad04b8c6d433288  C:/GEN/bGMYC4/benchmarks/bosmina/mcc_full.rds
127c990321a98465fce25e872c08a87b  C:/GEN/bGMYC4/benchmarks/bosmina/mcc_collapsed.rds
50b6f9dd71f317da42fdcccc7785649b  C:/GEN/bGMYC4/benchmarks/bosmina/trees_collapsed_800.rds
cf138862ee8fa6045a52e2061cbbc026  C:/GEN/bGMYC4/benchmarks/bosmina/trees_full_800.rds
69f5df6e9d277d9b8d4727f15d7c8c41  C:/GEN/bGMYC4/benchmarks/bosmina/mcc_comparison.rds
edb2b8b5a59cddbe69c6d3b685d734b3  C:/GEN/bGMYC4/benchmarks/bosmina/haplotypes.csv

## Публикация
Публичны: make_baseline.R, README.md, renv.lock, timings.csv, B1_east10.rds, логи.
Слепки B2 (деревья и метки неопубликованного набора) — строго локально (.gitignore).

## sessionInfo()
R version 4.5.1 (2025-06-13 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 26100)

Matrix products: default
  LAPACK version 3.12.1

locale:
[1] LC_COLLATE=Russian_Russia.utf8  LC_CTYPE=Russian_Russia.utf8    LC_MONETARY=Russian_Russia.utf8 LC_NUMERIC=C                    LC_TIME=Russian_Russia.utf8    

time zone: Europe/Moscow
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] ape_5.8-1    bGMYC4_4.4.0

loaded via a namespace (and not attached):
 [1] tensorA_0.36.2.1     generics_0.1.4       renv_1.3.1           aricode_1.1.0        xml2_1.6.0           lattice_0.22-9       digest_0.6.39       
 [8] magrittr_2.0.5       evaluate_1.0.5       grid_4.5.1           pkgload_1.5.2        fastmap_1.2.0        rdtools_0.1.0        Matrix_1.7-5        
[15] rprojroot_2.1.1      processx_3.9.0       pkgbuild_1.4.8       sessioninfo_1.2.4    backports_1.5.1      brio_1.1.5           purrr_1.2.2         
[22] abind_1.4-8          cli_3.6.6            rlang_1.2.0          pak_0.9.5            ellipsis_0.3.3       commonmark_2.0.0     withr_3.0.3         
[29] cachem_1.1.0         devtools_2.5.2       otel_0.2.0           tools_4.5.1          parallel_4.5.1       memoise_2.0.1        checkmate_2.3.4     
[36] vctrs_0.7.3          posterior_1.8.1      R6_2.6.1             matrixStats_1.5.0    lifecycle_1.0.5      fs_2.1.0             usethis_3.2.1       
[43] pkgconfig_2.0.3      desc_1.4.3           callr_3.7.6          pillar_1.11.1        glue_1.8.1           Rcpp_1.1.1-1.1       xfun_0.60           
[50] tibble_3.3.1         rstudioapi_0.18.0    knitr_1.51           nlme_3.1-170         testthat_3.3.2       compiler_4.5.1       roxygen2_8.1.1      
[57] distributional_0.9.0


К3 (21.12.2026, коммит 64d3b51): checkrates() переписан (группировка по порогу +
алфавит, guard 0^0, dat=). Поле rates в слепках НЕ воспроизводится побитово текущим
пакетом: наблюдаемое расхождение ≤ 4.51e-15 отн. при объявленном допуске 1e-8
(вариант a, решение 18.12). Остальные научные поля (par / threshold_table / probmat /
specprobs / summary, conv у MCC) по-прежнему побитово. guard_default пиннит
likelihood = bgmyc.lik и сравнивает rates через all.equal(tolerance = 1e-8).