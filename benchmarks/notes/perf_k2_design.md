# К2 — дефолт bgmyc.lik_fast: предрегистрация (19.12.2026)

Среда: шаг 0 пройден (notes/k2_step0_env.txt): fast-lik @ 89750c6, bGMYC4 4.4.0,
отпечатки установленных функций == исходники, опции кэша NULL, md5 входов ok.
Сессия: RStudio; установка по процедуре «remove.packages → Restart R → install».

## Решение (объявлено до правки)
Умолчание likelihood в трёх обёртках (singlephy / multiphylo / chains) меняется
bgmyc.lik → bgmyc.lik_fast. В bgmyc.gibbs likelihood остаётся обязательным.
bgmyc.lik не меняется — документированный путь побитового воспроизведения 4.3.x.
Механика кэша .fastcache не меняется (gibbs прикрепляет, chains — общий на дерево).

Решения автора 19.12.2026: (1) для MCC summary — identical кроме ESS[logpost],
для него относительный допуск 1e-8; (2) добавить тест-страж умолчания
test-k2-default.R; (3) блок 4.4.0 в README сейчас; (4) пин guard коммитится
до флипа отдельным коммитом.

## Правки (полный список)
1. R/bgmyc.singlephy.R — formal likelihood + roxygen @param likelihood.
2. R/bgmyc.multiphylo.R — formal likelihood.
3. R/bgmyc.chains.R — formal likelihood.
4. R/bgmyc.gibbs.R — комментарий про кэш (умолчание с К2 его читает).
5. R/bgmyc.lik_fast.R — заголовок/описание: default since 4.4.0.
6. benchmarks/baseline/guard_default.R — явный пин likelihood = bgmyc.lik (до флипа).
7. tests/testthat/test-lik-fast.R — шапка-политика (до флипа).
8. tests/testthat/test-k2-default.R — новый страж умолчания (в коммите флипа).
9. NEWS.md — «Defaults are unchanged» → раздел К2 с измеренными числами (после гейтов).
10. README.md — блок «What's new in 4.4.0 (dev)».
11. man/ — регенерация document().
Виньетки: stale-текста нет (сверено 19.12) — не правятся.

## Гейты (объявлены до прогонов)
Плечи: A = явный likelihood = bgmyc.lik; B = умолчание (обёртки вызываются БЕЗ
likelihood). Один seed = 42. Конфигурации и scale берутся из meta слепков и
mcc_comparison.rds БЕЗ транскрипции. Фикстуры: B1_east10 (10 деревьев, 215),
B2_100_hap (100 деревьев, 220 гаплотипов, IDX100 = round(seq(1,800,length.out=100)),
trees_collapsed_800.rds, md5 по make_baseline.R), B2_MCC_220 и B2_MCC_601
(bgmyc.chains: 4 цепи × 50000, burnin 5000, thinning 50, cores 4, dispersed,
затем bgmyc.pool).

| № | Проверка | Критерий |
|---|---|---|
| G1 | par[,1:3] (по деревьям / по цепям) | identical |
| G2 | accept | identical |
| G3 | max abs difference par[,4] | <= 1e-12 |
| G4 | threshold_table | identical; MCC строить как table(pl$par[,3]) с именем pl (ловушка dimnames) |
| G5 | spec.probmat | identical |
| G6 | specprobs | identical |
| G7 | summary | B1/B2: identical целиком (multibgmyc не зависит от logpost). MCC: identical все поля кроме ESS[4]; ESS[4] относительный <= 1e-8, наблюдаемое сообщить |
| G8 | checkrates | identical |
| G9 | guard_default.R (с пином) | ALL TRUE |
| G10 | test_local | 0 FAIL |
| G11 | бонус: плечо A == замороженный слепок | все научные поля identical (MCC — включая conv); доказательство пути 4.3.x на всех 4 фикстурах |

conv MCC между плечами — не гейт, наблюдение (производные logpost).
Замороженные слепки остаются эталоном 4.3.x, перезаморозка не нужна.
Отказ любого гейта → стоп, отчёт, решение автора; молча не смягчаем.

## Тайминги (описательные, не гейт)
gibbs-уровень: east10[[1]] (215), MCC-220, MCC-601; m = 50000, burnin = 5000,
thinning = 50, seed 42, start c(0.3, 1, 20), scale из meta (17 знаков).
Плечи: A = bgmyc.lik, B = bgmyc.lik_fast (то, во что разрешается умолчание).
Прогрев обоих плеч — в отброс; 5 циклов, ротация AB/BA; gc перед каждым плечом;
канарейка каждый цикл (300 × crossprod 200×200, без RNG). Сообщаем поцикловые
B/A, медиану отношений и отношение медиан, разброс канарейки; тревога при
max/min канарейки > 1.5× (повторить или стоп). Абсолютные времена между
сессиями не сравниваем. Сквозное время пула B2_100_hap (cores 16) — наблюдение
из гейт-прогонов.

## Бюджет
~40–60 мин машинного времени (плечо A на 50k медленнее fast примерно в 7–20×).