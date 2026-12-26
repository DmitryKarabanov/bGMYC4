# К2 гейты (протокол B; предрегистрация perf_k2_design.md)
bGMYC4 4.4.0 | 2026-12-21 09:02:28
Плечи: A = явный bgmyc.lik; B = умолчание (без likelihood). seed 42.

## B1_east10
G1 TRUE | G2 TRUE | G3 TRUE | G4 TRUE | G5 TRUE | G6 TRUE | G7 TRUE | G8 TRUE
max|dlogpost| = 2.274e-13 (<= 1e-12)
G11 (A == слепок): par TRUE threshold_table TRUE probmat TRUE specprobs TRUE summary TRUE rates TRUE
время с: A 50.2 | B 7.2 (сквозное наблюдение, не ротация)

## B2_100_hap
G1 TRUE | G2 TRUE | G3 TRUE | G4 TRUE | G5 TRUE | G6 TRUE | G7 TRUE | G8 TRUE
max|dlogpost| = 5.684e-14 (<= 1e-12)
G11 (A == слепок): par TRUE threshold_table TRUE probmat TRUE specprobs TRUE summary TRUE rates TRUE
время с: A 628.4 | B 60.2 (сквозное наблюдение, не ротация)

## B2_MCC_220
G1 TRUE | G2 TRUE | G3 TRUE | G4 TRUE | G5 TRUE | G6 TRUE | G7 TRUE | G8 TRUE
max|dlogpost| = 5.684e-14 (<= 1e-12)
G11 (A == слепок): par TRUE threshold_table TRUE probmat TRUE specprobs TRUE summary TRUE rates TRUE conv TRUE
время с: A 56.4 | B 6.3 (сквозное наблюдение, не ротация)
ESS[4] отн. = 0.000e+00 (<=1e-8); conv между плечами: max|dRhat| 0.00e+00, max|dESSbulk| 0.00e+00 (наблюдение)

## B2_MCC_601
G1 TRUE | G2 TRUE | G3 TRUE | G4 TRUE | G5 TRUE | G6 TRUE | G7 TRUE | G8 TRUE
max|dlogpost| = 4.547e-13 (<= 1e-12)
G11 (A == слепок): par TRUE threshold_table TRUE probmat TRUE specprobs TRUE summary TRUE rates TRUE conv TRUE
время с: A 146.8 | B 27.6 (сквозное наблюдение, не ротация)
ESS[4] отн. = 0.000e+00 (<=1e-8); conv между плечами: max|dRhat| 0.00e+00, max|dESSbulk| 0.00e+00 (наблюдение)

G9 guard_default ALL TRUE: TRUE
G10 test_local: FAIL 0 | WARN 0 | SKIP 0 | PASS 1649
ИТОГ: ВСЕ ГЕЙТЫ ЗЕЛЁНЫЕ
