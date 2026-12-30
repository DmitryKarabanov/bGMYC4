# К1b «до»: .vi / bgmyc.median, пул Bosmina U=18110 (18.12.2026)

Среда: HEAD 2ff17a6 | bGMYC4 4.4.0 | R version 4.5.1 (2025-06-13 ucrt) | BLAS:  | RNG: Mersenne-Twister/Inversion/Rejection
md5 входов: trees_collapsed_800.rds 50b6f9dd71f317da42fdcccc7785649b | B2_800_hap.rds ac6a84493ab859c34f0c3ecde966b5ca
Протокол: батчи с gc перед каждым, медиана; полный median с дефолтами (cover=0.99, K=1000).

## Гейты пула
U=18110, выборок=720000, типсов=220, сумма весов=1.000000000000, mean k=36.9114 (якорь 36.9114), partitions=2.71 с

## Тайминги «до»
.vi: 135 / 100 / 115 / 110 / 110 мкс/вызов (5×2000, seed 42); медиана 110.0 мкс. Якорь 1.1: 166.7 мкс (иная сессия, ориентир).
Кандидат (18110 VI): 1.74 / 1.83 с. Полный median: 2021.2 с (33.7 мин), K=1000, exact=FALSE.
Память: object.size(p)=18.8 МБ; пик heap за median=817 МБ (gc reset→max used).

## Ответ (якоря findings 1.1/1.2)
линий 36 (якорь 36) | вес 0.004106 (якорь 0.0041) | expected VI 0.298504 нат (якорь 0.2985) | row=295

## Заморозка для A/B после патча (benchmarks/bosmina/, под .gitignore)
local_k1b_A_funcs.rds — env A: .vi + median со СТАРЫМ кодом (частный env, переживает переустановку);
local_k1b_pool_partitions.rds — p; local_k1b_median_before.rds — m (эталон сверки).

## Предрегистрация гейтов К1b (объявлено ДО патча)
- partition / row / n_clusters: identical; vi / expected_vi: <=1e-10 (tabulate меняет порядок суммирования H_joint);
- порог ties 1e-12 в median не меняется; .vi-guard: is.integer && min>0 && max<=length, иначе fallback table;
- после патча: A/B попеременно в одной сессии с gc (A из local_k1b_A_funcs.rds), медиана из 5 батчей.
Полное время скрипта: 34.1 мин.
