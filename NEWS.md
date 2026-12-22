# bGMYC4 4.4.0

## New features

- `bgmyc.lik_fast()` — the default `likelihood` since 4.4.0 (K2) in
  `bgmyc.singlephy()`, `bgmyc.multiphylo()`, `bgmyc.chains()` and `bgmyc.gibbs()`.
  Powers are taken only over the distinct values of the coalescent block, and the
  column sums are obtained with a single BLAS call, so the matrix of powered
  lineage counts is never materialised. Measured end-to-end on 5,000-iteration
  chains: 18x (200 tips), 23x (220 tips), 7.5x (601 tips); the fixed cost of
  building the tables amortises over longer chains.
- `bgmyc.export()` — write a species partition as a two-column CSV (`tip,cluster`)
  for downstream tools such as `delimtools`. Accepts a named vector (e.g. the
  VI-median partition, optionally expanded to individuals) or a list of clusters
  (e.g. the point estimate). Cluster ids are canonical integers numbered by first
  appearance; labels are quoted; the file is written in UTF-8. SPART export is
  deferred on demand.
- Convergence diagnostics now use built-in base-R implementations:
  rank-normalized split-Rhat (bulk/tail, matching `posterior`) and the
  Geyer ESS family (basic/bulk/tail). `summary()` and `bgmyc.convergence()`
  no longer require `mcmcse`; the package has been removed from Suggests.
- ESS now follows the Geyer initial-sequence estimator as implemented in
  `posterior`. Under antithetic autocorrelation the estimate can exceed the
  number of retained samples; earlier versions capped ESS at n.
- `bgmyc.median()` gains a `cores` argument (parallel candidate evaluation; 
  bit-identical to sequential). VI internals use guarded `tabulate()` joint counts 
  and precomputed partition entropies; the point estimate is unchanged 
  (partition identical, VI within 1e-10).
- `bgmyc.lik_fast()`: alphabet cap raised 10→20 (measured neutral on small trees, 
  ~23% faster on 600-tip trees; caps below 10 are markedly slower on large trees) 
  and a bounded table cache with per-table / total memory ceilings. Cap and ceilings 
  are overridable via `options(bgmyc.fast_cap=, bgmyc.fast_table_max=, bgmyc.fast_mem_max=)`. 
  Samples and acceptance remain bit-identical.
- **Bug fix — `checkrates()` and `0^0`.** Empty intervals no longer contribute rate
  when the rate-change exponent is `0`. Previously `0^0` evaluated to `1`, inflating
  the denominator and underestimating `lambda.coal` (7.7% on a boundary probe).
  Empty intervals now contribute zero for any exponent, consistent with
  `gmyc.5parameter.lik()`.
- **Bug fix — degenerate thresholds.** `checkrates()` returns `lambda.coal = NA`
  for a threshold with no multi-tip species (previously `NaN`), and `NA` rows for
  thresholds outside `2..Nnode` or equal to `NA`.
- **Faster `checkrates()`.** Samples are grouped by threshold and each denominator
  is collapsed over the alphabet of lineage counts, so cost follows the number of
  distinct thresholds rather than the number of samples; the result matrix is
  preallocated. Paired same-session benchmarks: **4.1x** (10 trees x 215 tips),
  **3.6x** (100 x 220), **13.1x** (MCC, 220 tips), **3.9x** (MCC, 601 tips).
- **New `dat=` argument.** `checkrates(result, dat = )` reuses an existing
  `bgmyc.dataprep()` preparation for **single-tree** results: **26x** and **57x**
  on the two MCC benchmarks. For a `"multibgmyc"` pool passing `dat` is an error
  by design — each tree is prepared in turn.
- **Numerics.** Rates differ from 4.3.x by at most `4.5e-15` relative (observed
  maximum over four frozen fixtures; declared tolerance `1e-8`). Class, columns
  and row order are unchanged; sampler output is unaffected.
- `plot.interactive.probmat()` now renders tooltips via plotly `hovertemplate`
  (`%{y}`/`%{x}`/`%{z:.3f}`) with a 5-level interpretation matrix instead of one
  unique hover string per cell. On a 601-tip matrix the self-contained HTML shrinks
  ~4x (116 MB -> 29 MB); heatmap, tree alignment and interpretation thresholds are
  unchanged (K4).

## Default likelihood changed (K2)

- `bgmyc.lik_fast()` is now the default `likelihood` in `bgmyc.singlephy()`,
  `bgmyc.multiphylo()` and `bgmyc.chains()`. `bgmyc.gibbs()` still requires an
  explicit `likelihood`.
- `bgmyc.lik()` is untouched and remains the documented bit-for-bit reproduction
  path for 4.3.x: pass `likelihood = bgmyc.lik` to reproduce earlier runs.
- Validated under protocol B on four fixtures (east10: 10 trees x 215 tips; a
  100-tree posterior pool of 220 haplotypes; two MCC trees, 220 and 601 tips),
  one seed, two arms (default vs explicit `bgmyc.lik`): sampled `py/pc/t`,
  acceptance rates, threshold tables, `spec.probmat()`, `bgmyc.spec()`
  probabilities, `summary()` and `checkrates()` were **bit-identical**; the
  log-posterior column differed by at most 4.6e-13 (declared tolerance 1e-12).
  ESS and split-Rhat were bit-identical as well.
- The explicit-`bgmyc.lik` arm also reproduced the frozen reference snapshots
  bit-for-bit on all four fixtures.
- Speed (50,000-iteration chains; paired A/B in one session, arm rotation, gc,
  canary): the default is 9.2x faster on 215 tips, 12.7x on 220 tips and 8.3x on
  601 tips. A 100-tree pool ran 628 s -> 60 s.
- `bgmyc.lik_fast()` falls back to `bgmyc.lik()` when the threshold has no
  multi-tip species, when the value alphabet is large relative to the number of
  species, and when called outside the sampler.

## Documentation

- Corrected the demographic interpretation of the coalescent rate-change parameter
  `pc`: `pc < 1` corresponds to a **deficit** of recent coalescent events (growing
  populations, selective sweep), `pc > 1` to an **excess** (declining populations,
  subdivision, balancing selection). The previous wording had the direction reversed,
  following Pons et al. (2006); Fujisawa & Barraclough (2013) explicitly correct this.
  Documentation only — no change to code, defaults or results.

# bGMYC4 4.3.1

## Breaking changes

* `bgmyc.singlephy()`, `bgmyc.multiphylo()` and `bgmyc.chains()` now use
  adaptive defaults: `t2 = NULL` sets the threshold prior to the full range
  `[max(2, t1), Nnode]`, and `start = NULL` starts the chain at the midpoint
  of each prior interval. Explicit `t2` / `start` values behave as before.
  This replaces the old fixed defaults (`t2 = 51`, `start = c(1, 0.5, 50)`),
  which silently truncated the threshold prior on trees with more than ~52 nodes.

## Major improvements

* `fix_ultrametric()` now genuinely repairs rounding-level non-ultrametricity:
  branch lengths are rounded and all tips are then re-aligned to the deepest
  tip by extending only terminal branches, within a budget set by the rounding
  precision. Genuinely non-clock trees are still rejected with a clear message.

## Bug fixes

* `spec.probmat()` aligns tip order across trees before pooling, so pooled
  conspecificity probabilities are correct even when trees differ in tip order.
* `bgmyc.spec()` validates the `cmatrix` argument up front and returns a clear
  error instead of a cryptic `subscript out of bounds`.
* `.tip_descendants()` uses an order-robust traversal, so descendant sets are
  correct even when internal branches have zero length.
* `bgmyc.gibbs()`: removed duplicated threshold-prior warnings.
* `bgmyc.dataprep()`: trees with fewer than 3 tips are rejected with a clear error.
* `bgmyc.lik()`: returns `-Inf` instead of erroring when the threshold is out of range.
* `bgmyc.singlephy()`: the retained-samples message now reports an integer count.
* `bgmyc.convergence()`: the `flag` column is no longer `NA` when `mcmcse` is
  not installed.

## Documentation and tests

* Added `set.seed()` to all stochastic examples for reproducibility.
* Clarified the provenance of the bundled `east10` dataset.
* `CITATION` now cites the package (Karabanov) and the foundational method
  (Reid & Carstens 2012); Noah Reid is credited as contributor and copyright
  holder of the original bGMYC code.
* Removed unused `Suggests` (`future`, `future.apply`, `htmltools`).
* Added a `testthat` suite (230 checks) covering adaptive defaults,
  `fix_ultrametric()`, `spec.probmat()`, descendant traversal and `cmatrix` validation.

---

# bGMYC4 4.2.0 (2026-05-15)

*Initial release on CRAN (published as 4.1.6 due to version conflict).*

- Bayesian GMYC implementation for species delimitation.
- MCMC sampling of Yule/coalescent threshold with flexible priors.
- Multi-tree analysis with phylogenetic uncertainty pooling.
- Interactive diagnostics: trace plots, acceptance rates, ESS.
- Conspecificity probability matrices and point estimates.
- BEAST2-ready workflow with Nexus annotation handling.
- `summary()` now reports the absolute (`post_width95`) and relative (`rel_width95`) width of the 95% posterior interval, alongside the existing `contraction` metric. Since contraction depends on the width of the prior, it cannot be compared across different datasets; an integer-based HPD width (`post_hpd_width`) has been added. Existing fields remain unchanged.
- `summary.multibgmyc()` now includes a pooled `prior_check`, annotated as a mixture across trees.
- The `py2 > 2` warning now states the measured mechanism: the Yule term `n^py` can mimic the coalescent burst near the tips, admitting a degenerate mode that longer chains do not resolve. It recommends `py2 <= 2` for single-tree delimitation.