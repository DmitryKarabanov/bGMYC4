# Визуализация — предрегистрационный дизайн

**Дата:** 23.12.2026
**Ветка:** fast-lik
**Цель релиза:** 4.4.1
**Статус:** открыт

---

## Принятые решения (23.12.2026)

| # | Решение | Статус |
|---|---------|--------|
| 1 | Архитектура **A1** (plotly + `htmlwidgets::onRender`, предрасчитанный payload в R, тонкий JS-клей, без новых Suggests) | принято |
| 2 | **Две точки входа**: расширенный `plot.interactive.probmat(..., tree_mode, node_posterior)` + новая `plot.interactive.partitions(p, m, b, tree, ...)` с общим ядром `.tree_panel` | принято |
| 3 | Дефолт раскраски: **рёбра = BEAST posterior**, **типсы/блоки = разбиение при t** | принято |
| 4 | Синхронизация: hover + общий зум; **клик-по-узлу → прыжок t** откладываем в улучшения | принято |
| 5 | Продолжаем на **fast-lik**, слияние с main потом с визуализацией | принято |
| 6 | **inst/scripts/bGMYC4.R** перепишем заново — не трогаем сейчас | принято |

---

## Архитектура A1

**Суть:** plotly-теплокарта (из K4) + векторное дерево (scatter-трейсы вместо PNG) + HTML range-input для ползунка разбиений. Новый JS-код — ~300–400 строк, применяет предрасчитанный в R payload через `Plotly.restyle`/`relayout`.

**Зависимости:** `plotly`, `htmlwidgets`, `base64enc` — уже в Suggests. Новых нет.

**Контракт K4:** старый PNG-режим остаётся умолчанием (`tree_mode = "png"`), K4-гейты зелёные.

---

## API

### 1. `plot.interactive.probmat` (расширенная)

~~~r
plot.interactive.probmat(x, tree,
                         tree_mode = c("png", "vector"),
                         node_posterior = NULL,
                         palette = "green",
                         show_tree = TRUE,
                         tree_width = 0.3,
                         width = 1400,
                         height = 1000,
                         save_html = NULL,
                         ...)
~~~

**Новые аргументы:**
- `tree_mode`: `"png"` (дефолт, K4) или `"vector"` (новый векторный режим).
- `node_posterior`: именованный numeric-вектор (имена = `node.label`), значения в [0, 1]. Позиционный fallback: если имена не совпадают, сопоставляем по позиции. `NA` → серый.

**Возврат:** невидимо возвращает plotly-виджет (как в K4).

**Контракт K4:** при `tree_mode = "png"` поведение идентично K4 (hovertemplate, base64 PNG, layout).

### 2. `plot.interactive.partitions` (новая)

~~~r
plot.interactive.partitions(p, m = NULL, b = NULL, tree,
                            tree_mode = "vector",
                            node_posterior = NULL,
                            palette = "green",
                            show_tree = TRUE,
                            tree_width = 0.3,
                            width = 1400,
                            height = 1000,
                            save_html = NULL,
                            ...)
~~~

**Аргументы:**
- `p`: объект `bgmycpartitions` (из `bgmyc.partitions()`).
- `m`: объект `bgmycmedian` (из `bgmyc.median()`). Если `NULL` — вычисляется внутри.
- `b`: объект `bgmycball` (из `bgmyc.ball()`). Если `NULL` — вычисляется внутри.
- Остальные (`tree`, `tree_mode`, `node_posterior`, `palette`, `show_tree`, `tree_width`, `width`, `height`, `save_html`) — как в `plot.interactive.probmat`.

**Возврат:** невидимо возвращает plotly-виджет.

### 3. Общее ядро `.tree_panel` (внутренняя функция)

~~~r
.tree_panel <- function(tree, tree_mode, node_posterior,
                        payload_partitions = NULL,
                        palette, show_tree, tree_width,
                        width, height, save_html) {
  # 1. .tree_layout (координаты узлов/рёбер)
  # 2. Построение дерева: векторные трейсы (если "vector") или PNG (если "png")
  # 3. Построение теплокарты: разбиения (если payload_partitions) или probmat
  # 4. Сборка layout (синхронизация, зум, ползунок)
  # 5. onRender JS-клей
  # 6. save_html или return
}
~~~

---

## Схема payload (R считает, JS применяет)

### Для `plot.interactive.partitions`

**R предрасчитывает:**

~~~r
payload <- list(
  tree = if (tree_mode == "vector") {
    list(
      segments = .tree_layout(tree),
      tips = list(label = tree$tip.label, x = ..., y = ...),
      nodes = list(label = names(node_posterior), x = ..., y = ...,
                   posterior = node_posterior)
    )
  } else NULL,
  partitions = list(
    U = nrow(p$partitions),
    labels = p$tips,
    matrix = p$partitions,      # U x ntip, integer
    weights = p$weights,        # длина U
    vi = m$vi,                  # длина U (до медианы)
    inside = b$inside,          # длина U, logical
    k = apply(p$partitions, 1L, max),
    median_row = m$row
  )
)
~~~

**JS применяет:**
- При движении ползунка — `Plotly.restyle` блоков теплокарты для строки `u`.
- Info-панель: `k`, `weights[u]`, `vi[u]`, бейдж «внутри 95%-шара».
- Синхронизация при наведении: подсветка клады в дереве / блока в теплокарте.

### Для `plot.interactive.probmat` (расширенная)

**R предрасчитывает:** `tree` (как выше) и `probmat` (упорядоченная матрица + метки).

**JS применяет:** синхронизацию наведения ячейка ↔ клад.

---

## Синхронизация

### Наведение в обе стороны

**Теплокарта → дерево:** при наведении на ячейку (i, j):
1. JS берёт предрасчитанную карту предков (MRCA).
2. Рёбра клады подсвечиваются (`opacity = 1`), остальные приглушаются (`0.3`).

**Дерево → теплокарта:** при наведении на узел дерева:
1. JS берёт descendant tips узла.
2. Соответствующие строки/столбцы подсвечиваются, остальные приглушаются.

**Реализация:** событие `plotly_hover` + `Plotly.restyle`. Payload несёт предрасчитанную карту `node → descendant tips` для O(1)-доступа.

### Общий зум

Ось типсов (y) у дерева и теплокарты общая — порядок одинаковый (cladewise, как в K4), поэтому зум синхронизируется естественно.

---

## Раскраска

### Рёбра дерева (статичная) — BEAST posterior

~~~r
get_pp_color <- function(pp) {
  if (is.na(pp)) return("#CCCCCC")
  pp <- max(0, min(1, pp))
  r <- round(255 * (1 - pp))
  g <- round(179 * pp)
  sprintf("#%02X%02X%02X", r, g, 0)
}
~~~

**Hover на ребре:** `Узел: {label}` + `Posterior: {value}`.

### Типсы/блоки теплокарты (динамическая) — разбиение при t

Канонические кластеры `1..k` из `bgmyc.partitions`; палитра — `green` / `viridis` / `RdYlBu` / `warm`.

---

## Нюансы

### Ties (клампинг)

Из-за клампинга `t != число видов` (урок проекта). На стопе показываем **и t, и фактический k**:

~~~r
info_text <- sprintf("t = %d, k = %d (weight = %.4f, VI = %.4f nats, %s)",
                     t, k, weight, vi,
                     ifelse(inside, "внутри 95%-шара", "вне"))
~~~

### Порядок стопов ползунка

- **Single:** стопы = уникальные разбиения (дедуп), упорядоченные по `k`.
- **Pool:** U = 18110 на Bosmina. Нативный plotly-слайдер не годится (18k делений) — используем HTML range-input, единый для single и pool. Значение = индекс строки в `partitions`.

### MCC-601 (16 отрицательных рёбер)

Клампинг **только для координат при отрисовке** (отрицательные рёбра → 0). Дерево для разбиений не трогаем — используем оригинал.

~~~r
# внутри .tree_layout
edge_len <- pmax(0, tree$edge.length)
~~~

---

## Бюджеты

### Вес HTML (ориентиры)

| Сценарий | Ориентир |
|----------|----------|
| Single (MCC-601), векторное дерево | ≤ 35 МБ (теплокарта ~28.6 + дерево ~1–2 + payload ~1–5) |
| Pool (Bosmina 800-hap, U = 18110) | ~40–50 МБ |

**Цель:** не превышать 50 МБ (single) / 60 МБ (pool). При превышении — оптимизация payload (бинарное кодирование).

### Время сборки

| Сценарий | Ориентир |
|----------|----------|
| Single | < 5 с |
| Pool | < 30 с |

Замерим в Виз-1 / Виз-2.

---

## Допуски

| Что сравниваем | Допуск |
|----------------|--------|
| `tree_mode = "png"` против K4 | identical |
| Координаты `.tree_layout` против ape `plot.phylo` | ≤ 1e-8 |
| Partitions/weights против `bgmyc.partitions()` | identical |
| VI до медианы против `bgmyc.median()$vi` | ≤ 1e-10 |
| `inside` против `bgmyc.ball()$inside` | identical |
| Реконструкция probmat из взвешенных разбиений | ≤ 1e-10 |
| Блоки контигуальны в порядке дерева | строго |

---

## Гейты

### Testthat

**Виз-2 (дерево):** координаты против ape; `node_posterior` именованный vs позиционный; отрицательные рёбра не роняют layout; `tree_mode="png"` идентичен K4.

**Виз-1 (ползунок):** partitions/weights identical; VI ≤ 1e-10; `inside` identical; реконструкция ≤ 1e-10; блоки контигуальны.

**Финализация:** детерминизм `save_html` (два запуска идентичны, кроме случайного widget-id).

### Smoke-чеклист JS (вручную)

Для каждой фикстуры (east10, MCC-220, MCC-601, pool Bosmina):
1. Открыть HTML в браузере.
2. Подвигать ползунок — блоки перерисовываются, панель обновляется.
3. Наведение на ячейку — подсвечивается клада в дереве.
4. Наведение на узел — подсвечиваются типсы в теплокарте.
5. Зум синхронизируется.
6. Сохранённый файл открывается и остаётся интерактивным.

---

## Тестируемые инварианты

1. **Контракт K4:** `tree_mode = "png"` идентичен прежнему поведению.
2. **Координаты дерева:** `.tree_layout` совпадает с ape (≤ 1e-8).
3. **Payload:** разбиения/веса/VI/inside идентичны источникам.
4. **Реконструкция:** из взвешенных разбиений probmat восстанавливается (≤ 1e-10).
5. **Контигуальность:** блоки не имеют разрывов в порядке cladewise.
6. **Детерминизм:** повторный `save_html` идентичен (±3 байта из-за случайного widget-id).

---

## Приватность

**Публично (в репо):** примеры на `east10`; тесты на симуляциях (S1a, S20/40/60).
**Локально (не коммитить):** HTML с Bosmina; артефакты протокола B.

В README зафиксировать: интерактивные примеры используют встроенный `east10`; для реальных данных запускать локально и не коммитить HTML.

---

## План работы

### Виз-2 (дерево)
- `.tree_layout` (координаты, кламп отрицательных рёбер).
- Векторные трейсы (рёбра, узлы, типсы).
- `node_posterior` (именованный + позиционный).
- Синхронизация наведения теплокарта ↔ дерево.
- Общий зум.
- Гейты: координаты против ape; K4-контракт; `node_posterior`.

### Виз-1 (ползунок)
- Payload из partitions/median/ball.
- HTML range-input (single + pool).
- Info-панель.
- Гейты: идентичность, реконструкция, контигуальность.

### Финализация
- Тесты (+ `safe_cores` для CI).
- `check --as-cran`.
- Smoke-чеклист JS.
- Демо на `east10` (публично) и на Bosmina (локально).

---

## Открытые вопросы (разберём в Виз-2)

1. **Бинарное кодирование payload**, если JSON превысит 50 МБ на pool (Int32Array для разбиений).
2. **Сжатие** (встроенный в `saveWidget` selfcontained уже минифицирует).
3. **Скорость наведения на pool** при U = 18110: предрасчёт карты предков для всех `u`, доступ за O(1).

---

## Приложения

### A. Сигнатуры внутренних функций

~~~r
.tree_layout <- function(tree, node_posterior = NULL) {
  # Вход: объект "phylo", опционально именованный вектор.
  # Выход: list(segments = data.frame(x, y, xend, yend, edge_color),
  #              tips = data.frame(label, x, y),
  #              nodes = data.frame(label, x, y, posterior))
  # Алгоритм: post-order обход, вычисление координат;
  # отрицательные рёбра клампятся к 0 (только для отрисовки).
}

.mrca_map <- function(tree) {
  # Вход: объект "phylo".
  # Выход: список "узел -> descendant tips".
}
~~~

### B. Примеры использования

~~~r
# Одно дерево (встроенный датасет)
data(east10)
res <- bgmyc.singlephy(east10[[1]], mcmc = 10000, burnin = 1000, thinning = 10)
pm <- spec.probmat(res)
plot.interactive.probmat(pm, east10[[1]], tree_mode = "vector",
                         save_html = "east10_interactive.html")

# Пул деревьев
p <- bgmyc.partitions(res_pool)
m <- bgmyc.median(p)
b <- bgmyc.ball(p, m)
plot.interactive.partitions(p, m, b, tree_pool, tree_mode = "vector",
                            save_html = "pool_interactive.html")
~~~

### C. Ссылки

- K4 (hovertemplate): `benchmarks/notes/perf_k4_design.md`, `perf_k4_after.md`.
- Разбиения/медиана/шар: `R/bgmyc.partitions.R`, `R/bgmyc.median.R`, `R/bgmyc.ball.R`.
- ROADMAP: раздел «Визуализация».