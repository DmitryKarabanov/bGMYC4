# К3 гейты (предрегистрация perf_k3_design.md)
bGMYC4 4.4.0 | HEAD 02f1c6c | 2026-12-21 11:29:29
A = замороженный checkrates (local_k3_A_checkrates.rds); B = установленный checkrates. Без MCMC.
## B1_east10
G1 структура (vs A и слепка): TRUE
G2 rel vs A: 2.697322e-15 (<=1e-8: TRUE) | max|d| 1.136868e-12
G8 rel vs слепок: 2.697322e-15 (<=1e-8: TRUE) | max|d| 1.136868e-12
## B2_100_hap
G1 структура (vs A и слепка): TRUE
G2 rel vs A: 3.158608e-15 (<=1e-8: TRUE) | max|d| 2.220446e-15
G8 rel vs слепок: 3.158608e-15 (<=1e-8: TRUE) | max|d| 2.220446e-15
## B2_MCC_220
G1 структура (vs A и слепка): TRUE
G2 rel vs A: 3.020629e-15 (<=1e-8: TRUE) | max|d| 1.332268e-15
G8 rel vs слепок: 3.020629e-15 (<=1e-8: TRUE) | max|d| 1.332268e-15
## B2_MCC_601
G1 структура (vs A и слепка): TRUE
G2 rel vs A: 4.505312e-15 (<=1e-8: TRUE) | max|d| 6.383782e-16
G8 rel vs слепок: 4.505312e-15 (<=1e-8: TRUE) | max|d| 6.383782e-16
G4 dat= single identical TRUE | multi ошибка TRUE | чужое дерево ошибка TRUE
G5 plot smoke (single + multi): TRUE
G6 guard_default: свежий (после установки) TRUE | полей 6 | ALL TRUE TRUE
   | version: 4.4.0
   | likelihood: bgmyc.lik (явный пин; путь воспроизведения 4.3.x)
   | rates: all.equal tolerance=1e-8 (K3, variant a); other fields identical
   | rates max|d|: 1.136868e-12 max rel: 2.697322e-15
   | par TRUE
   | threshold_table TRUE
   | probmat TRUE
   | specprobs TRUE
   | summary TRUE
   | rates TRUE
   | ALL: TRUE
G7 test_local: FAIL 0 | WARN 0 | SKIP 0 | PASS 1670 (внешний прогон 21.12, консоль автора)
ИТОГ К3 (G1-G8): ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ
