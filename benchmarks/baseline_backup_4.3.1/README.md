# Паспорт среды эталонного слепка 0.2 (bGMYC4)
Сгенерирован: 2026-12-02 09:57:36 (Europe/Moscow)
Коммит: 619bcbdd69c6976091bab49736e9388de3694458
R: R version 4.5.1 (2025-06-13 ucrt); RNGkind: Mersenne-Twister / Inversion / Rejection
Подпотоки: L'Ecuyer-CMRG, seed 42, nextRNGStream на индекс дерева (внутри multiphylo/chains).
ОС: Windows 11 x64 build 26100 (Sys.info() на Windows 11 занижает до «10»).
Ядер: 32; воркеров: 16.
bGMYC4 4.3.1 (CRAN; код == репозиторий, сверено 01.12.2026); ape 5.8.1; mcmcse 1.5.1; aricode 1.1.0; renv 1.3.1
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
[1] LC_COLLATE=Russian_Russia.utf8  LC_CTYPE=Russian_Russia.utf8    LC_MONETARY=Russian_Russia.utf8 LC_NUMERIC=C                   
[5] LC_TIME=Russian_Russia.utf8    

time zone: Europe/Moscow
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] aricode_1.1.0  testthat_3.3.2 ape_5.8-1      bGMYC4_4.3.1  

loaded via a namespace (and not attached):
 [1] ggiraph_0.9.6           tidyselect_1.2.1        subplex_1.9             viridisLite_0.4.3       dplyr_1.2.1             farver_2.1.2           
 [7] phytools_2.5-2          S7_0.2.2                optimParallel_1.0-2     fastmap_1.2.0           lazyeval_0.2.3          combinat_0.0-8         
[13] fontquiver_0.2.1        rex_1.2.2               digest_0.6.39           lifecycle_1.0.5         waldo_0.6.2             tidytree_0.4.8         
[19] magrittr_2.0.5          compiler_4.5.1          rlang_1.2.0             tools_4.5.1             igraph_2.3.1            data.table_1.18.4      
[25] phangorn_2.12.1         clusterGeneration_1.3.8 htmlwidgets_1.6.4       scatterplot3d_0.3-45    mnormt_2.1.2            RColorBrewer_1.1-3     
[31] pkgload_1.5.2           aplot_0.2.9             expm_1.0-0              numDeriv_2016.8-1.1     covr_3.6.5              withr_3.0.3            
[37] purrr_1.2.2             desc_1.4.3              grid_4.5.1              gdtools_0.5.0           ggplot2_4.0.3           scales_1.4.0           
[43] iterators_1.0.14        MASS_7.3-66             cli_3.6.6               mvtnorm_1.3-7           ellipse_0.5.0           treeio_1.35.0          
[49] generics_0.1.4          otel_0.2.0              rstudioapi_0.18.0       ggtree_4.1.1            httr_1.4.8              mcmcse_1.5-1           
[55] maps_3.4.3              parallel_4.5.1          ggplotify_0.1.3         geiger_2.0.12           yulab.utils_0.2.4       vctrs_0.7.3            
[61] Matrix_1.7-5            jsonlite_2.0.0          fontBitstreamVera_0.1.1 gridGraphics_0.5-1      fftwtools_0.9-11        patchwork_1.3.2        
[67] systemfonts_1.3.2       foreach_1.5.2           plotly_4.12.0           tidyr_1.3.2             glue_1.8.1              codetools_0.2-20       
[73] DEoptim_2.2-8           gtable_0.3.6            quadprog_1.5-8          tibble_3.3.1            pillar_1.11.1           rappdirs_0.3.4         
[79] htmltools_0.5.9         brio_1.1.5              deSolve_1.42            R6_2.6.1                doParallel_1.0.17       rprojroot_2.1.1        
[85] lattice_0.22-9          renv_1.3.1              fontLiberation_0.1.0    ggfun_0.2.0             fastmatch_1.1-8         Rcpp_1.1.1-1.1         
[91] coda_0.19-4.1           TreeSim_2.4             nlme_3.1-170            fs_2.1.0                pkgconfig_2.0.3        

## Проверка воспроизводимости (identical(old, new), та же машина)
B1_east10:   TRUE
B2_MCC_601:  TRUE
B2_MCC_220:  TRUE
B2_100_hap:  TRUE
B2_100_full: TRUE
B2_800_hap:  TRUE

## Сводка эталонных слепков (полные прогоны, seed 42)
B1_east10     порог 22.82, HPD [15, 35]
B2_MCC_601    порог 21.52, HPD [13, 33]
B2_MCC_220    порог 40.18, HPD [19, 61]
B2_100_full   порог 19.59, HPD [8, 31]
B2_100_hap    порог 37.32, HPD [17, 60]
B2_800_hap    порог 36.91, HPD [17, 60]

Наблюдения:
— маргинал 100 деревьев ≈ 800 (hap 37.32 → 36.91, HPD идентичен): B2-100-hap репрезентативен;
— эффект дубликатов на пуле 37.32/19.59 = 1.90 (MCC 1.87) — устойчив;
— усыновление прогонов 0.7b (27.11) воспроизведено 01.12 побитово;
— checkrates на 601 ≈ 2.8 с/дерево, однопоточно (дефект H7) — мишень 0.3.
Хеш в шапке — состояние кода на момент прогонов; закрывающий коммит 0.2 следует за ним.

## Журнал прогонов
Всего прогонов: 28; строк в timings.csv: 216.
Смоук: 3 конфигурации × (primary + verify). Полные: 6 primary + 16 verify.
Verify: три прохода — два частичных (без B2-800-hap) и один полный по всем шести;
все identical(old, new) = TRUE, все прогоны на коммите 619bcbd.
Прогоны разнесены на 01 и 02.12.2026 — детерминизм сохранился между сессиями и днями.
