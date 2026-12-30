# bGMYC4
## *Reid's Bayesian species delimitation, made reproducible and accessible*

<img src="man/figures/logo.png" align="right" height="139" alt="bGMYC4 logo" />

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

<!-- CRAN Version -->
[![CRAN status](https://www.r-pkg.org/badges/version/bGMYC4)](https://cran.r-project.org/package=bGMYC4)

<!-- Total Downloads -->
[![Total downloads](https://cranlogs.r-pkg.org/badges/grand-total/bGMYC4)](https://cran.r-project.org/package=bGMYC4)

<!-- Lifecycle -->
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)

<!-- R-CMD-check -->
[![R-CMD-check](https://github.com/DmitryKarabanov/bGMYC4/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/DmitryKarabanov/bGMYC4/actions/workflows/R-CMD-check.yaml)

**Bayesian General Mixed Yule-Coalescent (GMYC) model for species delimitation in R ≥ 4.0**

---

## 🌍 Overview 

`bGMYC4` implements the Bayesian GMYC model of Reid & Carstens (2012): MCMC sampling of the
threshold between Yule (speciation) and coalescent (within-species) branching on ultrametric
trees. Pooling samples over a posterior sample of trees propagates phylogenetic uncertainty
into marginal posterior probabilities of species limits and pairwise conspecificity.

---

## What's new in 4.4.1 (development branch `fast-lik`)

- **Fast likelihood is now the default.** `bgmyc.singlephy()`, `bgmyc.multiphylo()`
  and `bgmyc.chains()` use `bgmyc.lik_fast()`: the same profile likelihood with
  reordered summation, without materialising the matrix of powered lineage counts.
  Speedup measured at the sampler level (`bgmyc.gibbs()`, 50,000 iterations,
  burn-in 5,000, thinning 50, seed 42, per-fixture tuned scale): paired A/B in one
  session, five AB/BA cycles, warm-up discarded, gc before each arm, drift canary.
  Median ratios: **9.2x** (215 tips), **12.7x** (220 tips), **8.3x** (601 tips);
  a 100-tree pool ran 628 s -> 60 s. These are ratios on one machine under that
  protocol, not a guarantee: the gain depends on the tree, the proposal scale and
  on how much of a run is spent outside the likelihood (dataprep, post-processing).
  Protocol and raw numbers: `benchmarks/notes/perf_k2_timing.md`, plus
  `perf_k2_timing601_repeat.md` for the 601-tip repeat after a canary alarm.
- **Results do not change.** Protocol B, four fixtures, one seed, default vs
  explicit `bgmyc.lik`: sampled parameters, acceptance rates, threshold tables,
  conspecificity matrices, species probabilities, `summary()` and `checkrates()`
  are bit-identical; the log-posterior column differs by at most 4.6e-13.
  ESS and split-Rhat are bit-identical.
- **Reproducing 4.3.x.** `bgmyc.lik()` is untouched — pass `likelihood = bgmyc.lik`
  to reproduce earlier runs bit-for-bit.
- The CRAN release 4.3.1 is unaffected; 4.4.1 is the current development version.
- **Faster, safer `checkrates()`.** Branching-rate diagnostics are grouped by threshold
  and collapsed over the alphabet of lineage counts: **3.6-13x** in paired benchmarks.
  A new `dat=` argument reuses a prepared tree for single-tree results (**26-57x**).
  Empty intervals no longer contribute rate at exponent 0 (`0^0` bug), and thresholds
  without multi-tip species return `NA`. Rates change by at most 4.5e-15 relative;
  sampler output is untouched.
- **Interactive posterior explorer.** New `plot.interactive.partitions()`: a square
  vector tree coloured by clade posteriors, a conspecificity heatmap with block
  outlines and a posterior-weight-vs-lineages chart, driven by a slider; the header
  reports threshold, lineage count, posterior weight, VI distance to the median and
  credible-ball membership. `plot.interactive.probmat()` gains `tree_mode = "vector"`
  with per-node hover. No new dependencies.
- **Partition-level summaries.** bgmyc.partitions()/median()/ball() 
  (VI median + credible ball), haplotype collapse/expand, input-tree diagnostics 
  (bgmyc.treesample()), CSV export (bgmyc.export()).

---

## What's new in 4.3.1

- **Fast post-processing.** `spec.probmat()` and `bgmyc.spec()` exploit the fact that the species
  partition is a deterministic function of *(tree, threshold)*: tip descendants are computed once
  per tree, samples are tabulated by threshold, and clusters are built once per **unique** threshold
  and weighted by its frequency. Internal benchmark (215 tips, 2000 retained samples):
  `spec.probmat()` ~10 s → ~0.006 s; `bgmyc.spec()` ~9.5 s → ~0.04 s. Output is numerically
  equivalent to the previous per-sample implementation (max difference < 1e-14).
- **`fix_ultrametric()` is now an exported function** (it used to live only inside the helper script).
  It repairs rounding-level noise from BEAST exports and **refuses** genuinely non-clock trees
  instead of silently stretching branches.
- **Input validation.** `bgmyc.gibbs()` checks proposal widths and prior bounds, and warns when
  `py2`/`pc2` exceed interpretable values, when the threshold prior is truncated by `Nnode`,
  when the chain is too short, or when burn-in eats almost the whole chain.
- **Honest pooling.** If trees contributed unequal numbers of samples, `spec.probmat()` and
  `bgmyc.spec()` warn that trees are then weighted by sample count rather than equally.
- **`cmatrix` validation** in `bgmyc.spec()`: row names must cover all tip labels, so
  species-by-locality matrices can no longer be silently filled with the wrong rows.
- **Diagnostics:** `bgmyc.chains()`, `bgmyc.convergence()`, `bgmyc.pool()`, `hpd_discrete()`;
  `summary()` reports the pooled marginal threshold summary plus per-tree diagnostics.
- **Documentation** is fully generated by roxygen2; `NAMESPACE` is rebuilt from `@export` tags.
- **Bug fixes:** HPD type error in `summary.multibgmyc()`; a dead loop in `bgmyc.point()`;
  numerical guards (`0^0`, degenerate rates, stable log-density) in `gmyc.5parameter.lik()`;
  explicit root handling in `bgmyc.dataprep()`; graphics-device protection and removal of
  unused arguments in `plot.interactive.probmat()`.
  
---

## ✨ Key Features 

| Feature | Description |
|---|---|
| 🌲 Single & multi-tree analysis | Run GMYC on one tree, or pool over a posterior sample of trees |
| ⚡ Parallel multi-tree runs | `bgmyc.multiphylo(..., cores = k)` uses a `parallel` cluster; `cores = 1` (default) runs sequentially |
| 🎲 Reproducible RNG | `bgmyc.multiphylo(..., seed = 42)` assigns independent L'Ecuyer-CMRG substreams per tree |
| 📊 Interactive diagnostics | Trace plots, acceptance rates, ESS (built-in), rank-normalized R̂ via `bgmyc.convergence()` |
| 🌡️ Heatmap visualisation | Conspecificity matrices ordered by tree topology; static and interactive (`plotly`) |
| 🧬 BEAST-friendly workflow | The helper script in `inst/scripts/` reads BEAST trees via `treeio`, prunes outgroups and checks ultrametricity |
| 🐇 Pure-R post-processing | Threshold-aggregated, vectorised; no external `sort`/`uniq` dependencies |
| 📖 Full vignette | `vignette("bGMYC4", package = "bGMYC4")` |

---

## 📦 Installation 

### 🔹 From CRAN (recommended)
```r
install.packages("bGMYC4")
```

### 🔹 From GitHub (latest version)
```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("DmitryKarabanov/bGMYC4", build_vignettes = TRUE)
```

### 🔹 From source archive
```r
install.packages("path/to/bGMYC4.tar.gz", repos = NULL, type = "source")
# To build vignettes locally:
# install.packages("path/to/bGMYC4.tar.gz", repos = NULL, type = "source", build_vignettes = TRUE)
```

### 🔹 System requirements
- **R** ≥ 4.0.0 (as declared in `DESCRIPTION`; tested on R 4.5.x)
- **Required (`Imports`):** `ape` (≥ 5.0), `parallel` (ships with R)
- **Optional (`Suggests`):**
  - `plotly`, `base64enc`, `htmlwidgets` — interactive heatmaps and HTML export
  - `knitr`, `rmarkdown` — vignettes
  - `treeio`, `ggtree`, `dplyr` — BEAST annotation handling in the helper script
  - testthat, posterior, aricode — tests only, not needed at runtime.

---

## 🚀 Quick Start 

```r
library(bGMYC4)
data(east10)          # 10 posterior trees, 215 tips

## one tree (short chain for a smoke test)
result <- bgmyc.singlephy(
  phylo = east10[[1]],
  mcmc = 1000, burnin = 200, thinning = 10,
  py1 = 0, py2 = 1.5, pc1 = 0, pc2 = 2,
  t1 = 2, t2 = 35,
  scale = c(20, 10, 5), start = c(1, 0.5, 10)
)

plot(result)          # trace plots
summary(result)       # threshold mean + 95% HPD

## conspecificity matrix
prob_mat <- spec.probmat(result)
plot(prob_mat, east10[[1]])

## point estimate of species clusters
out <- bgmyc.point(prob_mat, ppcutoff = 0.5)
cat("Delimited clusters:", length(out), "\n")
```

For a publication-grade analysis, run many trees with long chains, e.g.

```r
res <- bgmyc.multiphylo(east10, mcmc = 10000, burnin = 1000, thinning = 100,
                        cores = 4, seed = 42)
pm  <- spec.probmat(res)
summary(res)
```

---

## 📚 Documentation 

| Resource | Command | Description |
|----------|---------|-------------|
| Package help | `?bGMYC4` | Function reference |
| Interactive tutorial | `browseVignettes("bGMYC4")` | Step-by-step workflow with diagnostics |
| Function details | `?bgmyc.multiphylo`, `?spec.probmat` | Parameter explanations |
| Built-in data | `?east10` | Simulated dataset for testing |
| Performance tips | `vignette("bGMYC4", package = "bGMYC4")` | Section "The interactive pipeline script" |
| Example | `inst/scripts/bGMYC4_pipeline.R` | Interactive pipeline script (readline-driven) |

---

## Workflow

1. **Preprocess trees.** Ultrametric, fully bifurcating, no zero-length terminal branches.
   Use `fix_ultrametric()` if BEAST export produced rounding-level noise.
2. **Tune on one tree.** `bgmyc.singlephy()` → `plot()` → acceptance rates and ESS.
3. **Run the posterior sample.** `bgmyc.multiphylo()` with the tuned settings.
4. **Summarise.** `spec.probmat()` → heatmap; `bgmyc.point()` for a point estimate;
   `bgmyc.spec()` for the full posterior of species partitions (optionally as
   species-by-locality matrices via `cmatrix`, for downstream community analyses).

## Parameters

| Parameter | Role | Typical values | Notes |
|---|---|---|---|
| `mcmc` | Chain length | 10 000 (test), 50 000+ (final) | Reid & Carstens (2012) used 10 000 per tree over 100 trees |
| `burnin` | Burn-in | 10–30 % of `mcmc` | The original study discarded 1 000 of 10 000 |
| `thinning` | Sampling interval | 10–100 | Reduces autocorrelation and RAM |
| `py1`, `py2` | Yule rate-change prior | `0`, `0.5–1.5` | λ ∝ n^py; values above ~1.5 blur the Yule/coalescent boundary |
| `pc1`, `pc2` | Coalescent rate-change prior | `0`, `1.0–2.0` | `pc = 1`: constant Ne; `< 1` → growing populations (deficit of recent coalescences); `> 1` → declining populations or subdivision (excess) |
| `t1`, `t2` | Threshold prior (number of species) | `2`, `min(Nnode, …)` | `t2` above `Nnode = ntips − 1` is unreachable; the prior is truncated and a warning is issued |
| `scale` | Proposal widths (py, pc, t) | `c(20, 10, 5)` | Tune via acceptance rates; aim for ~0.2–0.4 on long chains |
| `ppcutoff` | Threshold for **lumping** tips into species in `bgmyc.point()` | `0.05` (value used in the original bGMYC documentation), `0.01` | Single linkage; see "Choosing ppcutoff" below. Do **not** round the matrix before calling `bgmyc.point()` |

### Choosing `ppcutoff`

`spec.probmat()` returns the **marginal** posterior probability that two tips were placed in the
same species, pooled over all retained thresholds and (for `multibgmyc`) over all trees.
It is therefore **not** comparable to a clade posterior probability. A well-supported biological
species can show pairwise values well below 0.5 simply because the threshold posterior is broad
or because trees disagree, whereas pairs from different species usually sit close to 0.
The informative gap is near zero — which is why the original bGMYC documentation uses 0.05.

`bgmyc.point()` is a **single-linkage** procedure: tips join when P > cutoff and clusters merge
transitively. A species is therefore held together by its *weakest link*. Even when most pairs
inside a real species have P = 1, a single uncertain pair bridging two intraspecific lineages
(e.g. populations from different river basins) may be their only connection. Raising the cutoff
removes such bridges and fragments real species into phylogeographic subgroups, whereas pairs
from different species usually have P near 0 and remain separated even at very low cutoffs.
On empirical data the stability plateau is typically found at low values (0.001-0.05); the
original bGMYC documentation uses 0.05.

Choose the value from your own data:

```r
pm <- spec.probmat(res)          # do NOT round before bgmyc.point()
sw <- c(0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 0.9)
data.frame(cutoff = sw,
           clusters = vapply(sw, function(p) length(bgmyc.point(pm, p)), integer(1)))
```

Look for a **plateau** — a range of cutoffs where the number of clusters is stable — and check it
against independent evidence (morphology, geography, nuclear markers). Report the chosen cutoff
and the plateau in your methods section.

## Performance and parallelism

```r
## limit the number of workers used by the package
res <- bgmyc.multiphylo(trees, mcmc = 10000, burnin = 1000, thinning = 100,
                        cores = 8, seed = 42)
```

`bgmyc.multiphylo()` uses `parallel::makeCluster()`. Use the `cores` argument.

Post-processing cost depends on the number of **distinct thresholds**, not on the number of
retained samples, which is why long chains and large tree sets remain fast.

## Convergence diagnostics

- **Acceptance rates** are reported per chain (target ≈ 0.2–0.4 for long chains).
- **ESS** via a built-in base-R Geyer estimator (matches `posterior`; target > 400).
- **Split-R̂**: run several independent chains with `bgmyc.chains()` and summarise them with
  `bgmyc.convergence()` (target R̂<1.05, gate R̂ < 1.01 the default of `bgmyc.convergence()`
  and of the pipeline scrip).

> ⚠️ **R̂ is not computed across different trees.** Each posterior tree defines its own
> *conditional* posterior, so a cross-tree R̂ is not a valid convergence statistic.
> `summary()` therefore reports per-tree diagnostics alongside the pooled marginal summary.

## Troubleshooting

| Issue | Solution |
|---|---|
| `Your input tree is not ultrametric` | Try `fix_ultrametric(tr)`; if it still fails, the tree is genuinely non-clock — re-export from BEAST or check the clock model |
| `All trees must share the same tip label set` | Prune/rename tips so every tree has the same labels before `bgmyc.multiphylo()` |
| `'scale' must be three positive numbers` | Proposal widths must all be > 0 |
| `Prior bounds must satisfy py1 < py2 …` | Lower bound must be strictly below the upper bound |
| `cmatrix must have rownames covering all tree tip labels` | Set `rownames(cmatrix)` to the tip labels |
| `Trees contributed unequal numbers of samples` | Use identical `mcmc`/`burnin`/`thinning` for equal-weight model averaging |
| Interactive heatmap not saved | Install `plotly`, `base64enc`, `htmlwidgets` |

## Citation

If you use `bGMYC4`, please cite:

```bibtex
@Manual{bGMYC4,
  title  = {bGMYC4: Bayesian General Mixed Yule-Coalescent Model for Species Delimitation},
  author = {Karabanov, Dmitry},
  year   = {2026},
  note   = {R package version 4.3.1},
  url    = {https://github.com/DmitryKarabanov/bGMYC4}
}
```

Foundational work:

- Pons J, Barraclough TG, Gomez-Zurita J, et al. (2006) Sequence-based species delimitation for
  the DNA taxonomy of undescribed insects. *Systematic Biology* 55(4):595–609.
  doi:10.1080/10635150600852011
- Reid NM, Carstens BC (2012) *BMC Evolutionary Biology* 12:196.
  doi:10.1186/1471-2148-12-196

`citation("bGMYC4")` prints the software entry and the foundational references.

## License

GPL (≥ 3). See the DESCRIPTION file.

## Author

**Dmitry Karabanov** — dk[at]ibiw.ru
Institute for Biology of Inland Waters, RAS
ORCID: 0000-0001-6008-7441

Original bGMYC implementation: *Noah Reid*.

## Acknowledgements

This package was developed with assistance from the Qwen AI assistant (Alibaba Cloud), which
provided code review, debugging support and documentation drafting. All scientific decisions,
parameter choices and biological interpretations were made by the author.

---
> *bGMYC4 – Bayesian species delimitation, made simple, reproducible, and biologist‑friendly* 🌿🔬
