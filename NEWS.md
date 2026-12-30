# bGMYC4 4.4.1

## New features
* `plot.interactive.partitions()` — interactive posterior explorer. A square
  vector tree coloured by clade posterior probabilities, a square conspecificity
  heatmap with block outlines, and a chart of posterior weight against the
  number of lineages, all driven by a slider under the chart. The header reports
  the threshold, lineage count, posterior weight, VI distance to the median and
  credible-ball membership. Large posteriors are aggregated by lineage count
  (`by = "auto"`, `max_steps`). No new dependencies.
* `plot.interactive.probmat()` gains `tree_mode = "vector"`, `node_posterior`,
  `color_bins` and `panel_px`: an interactive square tree panel with per-node
  hover (node id, descendants, height, posterior). The default
  `tree_mode = "png"` behaviour is unchanged.
* `bgmyc.hapmap()` — build the individual-to-representative haplotype map directly
  from an aligned FASTA (or a character matrix), ready for `bgmyc.collapse()` /
  `bgmyc.expand()`. Sequences are compared literally (case-normalised); gaps and
  ambiguity codes are ordinary characters, so uncertain positions never merge
  distinct haplotypes. The representative is the first label in tree tip order.
  No new dependencies.
* Interactive panels: the diagonal block outlines for the selected partition are
  drawn with a thicker line, keeping per-cluster colours so cluster identity
  remains readable.
* Vignettes: the new `bGMYC4` vignette is a complete workflow and function
  reference on the bundled `east10` data. It covers every exported function,
  the collapse/expand cycle for duplicate individuals, the 100,000 x 4
  single-tree protocol and the interactive pipeline script
  `inst/scripts/bGMYC4_pipeline.R` (English, replacing `inst/scripts/bGMYC4.R`).
  It supersedes the `bGMYC4-interactive` vignette; `index` was updated,
  `reliability` is unchanged.

## Bug fixes
* `inst/scripts/bGMYC4_pipeline.R` now stops with an informative error when it
  is sourced outside an interactive session. Previously `readline()` returned
  an empty string there and the prompts for the tree files looped forever.
* `bgmyc.lik_fast()`: tables whose key space `L * NN` exceeds the 32-bit integer
  range are now refused up front (clean fallback to `bgmyc.lik()`) instead of
  relying on R's integer-overflow semantics. Relevant only when
  `bgmyc.fast_table_max` is raised above ~16 GiB; the default path is unchanged
  (bit-identical).
* `bgmyc.multiphylo()` and `bgmyc.chains()` now validate `cores` through the same
  helper as `bgmyc.median()`. Previously `cores = 0` or a negative value silently
  ran sequentially (the branch is `cores <= 1L`), while `NA`, `NULL`, character or
  vector input failed with obscure errors from `if` or `min`. Invalid values now
  raise `'cores' must be a positive integer.` in all three functions. Valid values
  are unaffected: sequential and parallel results are bit-identical to before.
* `spec.probmat()` and `bgmyc.spec()` now warn (with the number of dropped
  samples) when retained thresholds are `NA`, non-integer, or out of range,
  instead of silently renormalizing; `bgmyc.partitions()` raises a clear error
  for such input (previously an internal assertion failure, or silent
  misassignment for non-integer thresholds). Valid sampler output is unaffected
  (bit-identical).
* `bgmyc.convergence()` now checks that every chain's `par` matrix has at least
  4 columns (`py`, `pc`, `threshold`, `logpost`) and reports the offending
  chain(s) and their column count, instead of an obscure subscript error.
  Chains with extra columns are unaffected (bit-identical).
* `hpd_discrete()` now validates `prob` in (0, 1] and errors clearly otherwise,
  matching `bgmyc.ball()`/`bgmyc.median()`. Previously `prob > 1` silently
  returned the full value range and `prob <= 0` a degenerate interval. This also
  protects `summary()`, which forwards `prob`. Valid coverage is unchanged.
* `spec.probmat()`, `bgmyc.partitions()` and `bgmyc.spec()` now stop with an
  informative error when a result object lacks the `mrca` field (for example a
  `singlebgmyc` saved with only `tree` and `par`). Previously every sample
  silently collapsed to the degenerate partition in which every tip is its own
  lineage. Restore the field with
  `res$mrca <- bgmyc.dataprep(res$tree)$mrca.nodes`.
* `bgmyc.treesample()` no longer leaks its internal `set.seed()`: the caller's
  RNG state is saved and restored on exit, and a session without a seed stays
  seedless, including when the call errors before any draw. The diagnostics
  themselves are unchanged.
* `bgmyc.lik_fast()`: invalid values of `bgmyc.fast_table_max` /
  `bgmyc.fast_mem_max` (e.g. a character string) now fall back to the defaults
  exactly like `bgmyc.fast_cap`, instead of failing with "missing value where
  TRUE/FALSE needed". Documented in `?bgmyc.lik_fast`.
* `plot.bgmycrates()` no longer clips the rate-ratio traces. The axis ranges
  `[-1, 3]` (log10) and `[-10, 100]` (raw) are unchanged for data inside them and
  are widened only when the data fall outside. Columns are addressed by name
  instead of position, and a result with no finite ratio now reports this instead
  of failing inside `hist()`.
  
## Improvements

* `bgmyc.point()`: overlapping-membership warnings are now emitted once per call
  instead of once per affected tip, and merge progress is reported as a single
  message with the number of merge operations; the warning wording is clarified.
  Clustering is unchanged (single linkage). Internally, clusters are built by tip
  position with the probability row extracted once per tip and the merge loop
  using a preallocated mask and a single `unlist()` per pass. Output is identical
  across the cutoff sweep (215- and 601-tip fixtures); the positional rewrite is
  ~4.5x faster on a 601-tip matrix (paired same-session benchmark).
* `bgmyc.median()`: in exact mode (all unique partitions are candidates) the
  symmetric VI matrix is computed once over its upper triangle and mirrored, and
  the median's own row is reused for `$vi` — U(U+1)/2 joint-entropy calls instead
  of U(U+1). Measured 1.97x faster at U=297 (paired same-session benchmark,
  sequential). The selected partition and its row are unchanged; `$vi` may differ
  by ~1e-16 because mirrored entries are copied rather than recomputed. The top-K
  path for large pools is unchanged (bit-identical), so pooled results are
  unaffected. Memory: U^2 doubles (8 MB at the default `max_exact = 1000`).
* Vignette `bGMYC4`: numeric results quoted in prose are computed inline from
  the run objects instead of being hard-coded, so they cannot drift from the
  code. The default-scale acceptance and both rate-gap medians are now printed,
  and the threshold-stay share of the reported acceptance is explained.

# bGMYC4 4.4.0

* `bgmyc.lik_fast()` — the default `likelihood` since 4.4.0 (K2) in
  `bgmyc.singlephy()`, `bgmyc.multiphylo()` and `bgmyc.chains()`.
  `bgmyc.gibbs()` has no default for `likelihood` and still requires it explicitly.
  Powers are taken only over the distinct values of the coalescent block, and the
  column sums are obtained with a single BLAS call, so the matrix of powered
  lineage counts is never materialised. For measured speed see
  "Default likelihood changed (K2)" below (paired same-session benchmarks,
  50,000-iteration chains); the fixed cost of building the tables amortises
  over longer chains.
  
## New features

* `bgmyc.partitions()` — posterior distribution of species partitions. Every
  retained sample defines a partition of the tips deterministically through its
  threshold; identical partitions are deduplicated and their frequencies become
  posterior weights. Returns canonical cluster labels, per-sample indices and
  (tree, threshold) provenance. Deterministic; no random numbers.
* `bgmyc.median()` — VI-median partition: the point estimate minimising the
  posterior expected variation of information. Exact medoid for pools with up to
  1000 unique partitions; larger pools restrict candidates to the highest-weight
  partitions covering 99% of the mass (the objective is still summed over the
  full posterior). Optional `cores` workers; results are bit-identical to the
  sequential run.
* `bgmyc.ball()` — credible ball of partitions around the VI median in raw VI
  distance (nats): radius, mass actually covered, range of cluster counts inside,
  and the posterior weight of the median itself (`median_mass`).
* `bgmyc.collapse()` / `bgmyc.expand()` — collapse a tree to one representative
  per haplotype before analysis and expand partitions back to individuals
  afterwards (a haplotype is never split). The map is validated: coverage,
  idempotence, representatives present among the tips.
* `bgmyc.treesample()` — diagnostics for a posterior sample of input trees
  without running MCMC: Geyer ESS for tree statistics, lineages-through-time
  counts and targeted pairwise conspecificity indicators; flags negative internal
  branches (a TreeAnnotator artefact invisible to `is.ultrametric()`), checks
  haplotype integrity, warns about a degenerate VI median.
* `bgmyc.export()` — writes a partition as a two-column CSV (`tip,cluster`) for
  downstream tools; accepts a named vector or a list of clusters, canonical
  integer ids, UTF-8. SPART export is deferred.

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
  
### Performance (results unchanged)

* `bgmyc.dataprep()`: per-threshold event/lineage matrices are built in a single
  local pass instead of repeated `ifelse()` scans. Paired same-session benchmark:
  1.43 s -> 0.61 s on a 601-tip tree (2.34x); output `identical()`.
* `bgmyc.gibbs()`: the prior is evaluated before the likelihood, so states rejected
  by the prior no longer cost a likelihood call, and a threshold proposal that
  rounds back to the current value is recognised as a stay. Likelihood calls per
  50,000 iterations: 149,757 -> 131,357 (-12.3%). Sampled values and acceptance
  rates are bit-identical; the RNG draw order is preserved.
* Multi-tree wrappers use `parallel::parLapplyLB()` for load balancing. Results are
  invariant to the number of workers (checked with 1 and 4 cores).
* `checkrates()`: samples are grouped by threshold and each denominator is
  collapsed over the alphabet of lineage counts, so the cost follows the number
  of distinct thresholds rather than the number of samples (3.6-13x in paired
  same-session benchmarks; numerically equivalent up to 4.5e-15 relative on the
  benchmark fixtures). A new `dat=` argument reuses an existing
  `bgmyc.dataprep()` preparation for single-tree results (26-57x).
* `bgmyc.median()`: guarded `tabulate()` joint counts, precomputed entropies and
  optional parallel workers. Full median on a 100-tree pool (18110 unique
  partitions): 2021 s -> 31 s with 16 workers, peak memory 817 -> 132 MB; the
  selected partition is bit-identical.
* The `bgmyc.lik_fast()` cache is bounded: alphabet cap `L <= 20 * n`
  (`options(bgmyc.fast_cap=)`), 128 MiB per table and 4 GiB per cache
  (`bgmyc.fast_table_max`, `bgmyc.fast_mem_max`). Ineligible thresholds fall back
  to `bgmyc.lik()` bit-for-bit.

## Bug fixes

* `checkrates()`: empty intervals no longer contribute rate at exponent 0
  (`0^0` is treated as 0, not 1), and thresholds without multi-tip species return
  `lambda.coal = NA` instead of a spurious rate. Rates change by at most 4.5e-15
  relative on the benchmark fixtures; sampler output is untouched.

## Diagnostics and dependencies

* ESS and split-Rhat are now computed in base R (Geyer bulk/tail estimators;
  rank-normalised split-Rhat), cross-checked against `posterior` (tolerance
  1e-8). `mcmcse` is no longer used and was removed from `Suggests`; `posterior`
  and `aricode` are `Suggests`-only test oracles. Diagnostic values may differ
  from 4.3.x (the estimator changed); sampled parameters and all partition-level
  results are unchanged.
  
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