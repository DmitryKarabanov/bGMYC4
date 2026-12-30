# Contributing to bGMYC4

bGMYC4 is author-led research software implementing the Bayesian GMYC model of
Reid & Carstens (2012). Contributions are welcome; development is staged in ROADMAP.md.

## Ways to contribute
- Bug reports and feature requests: open a GitHub issue. Please check ROADMAP.md
  first and reference the relevant stage.
- Pull requests: docs, tests and vignettes are welcome anytime. For changes to the
  statistical core (likelihood, priors, proposals, defaults), open an issue first.

## Development setup
- R >= 4.0 (tested on 4.5.x). Hard dependencies: ape (>= 5.0) and parallel.
- Install the branch with devtools::install(); run testthat and R CMD check --as-cran
  (must pass with 0 errors / 0 warnings).
- Benchmarks live in benchmarks/ with their own renv. Heavy or historical tools
  (mcmcse, aricode, posterior) stay there and must not enter package Imports.

## Coding standards
- Pure R. Imports are ape + parallel only. No compiled code or new hard dependencies
  without measured justification (ROADMAP principle 2, stage 4.1).
- roxygen2 for documentation; NAMESPACE is rebuilt from @export tags.
- Base-R Geyer ESS and rank-normalized split-Rhat; posterior is the test reference
  (Suggests). VI is pure R, cross-checked against aricode in benchmarks.
- Tolerances (ROADMAP section 3): identical() for same-machine/seed reruns; <= 1e-8
  for reordered log-likelihood and ESS/Rhat vs posterior; <= 1e-10 for post-processing and VI.

## Validation (important)
- Changes to likelihood, priors, proposals, point estimation, pooling, diagnostics or
  defaults require Protocol B (ROADMAP section 5) on the natural Bosmina dataset plus
  simulation gates.
- Accuracy is claimed only on simulations with known truth. On natural data we report
  reliability and plausibility, never "more accurate".
- The reference snapshot (benchmarks/baseline) is authoritative: changing its numbers
  without scientific justification is a regression.

## Data policy
- Bosmina trees and label maps are unpublished and must not be committed. Only
  aggregates (numbers, tables, scripts) belong in the public repository.

## Commits and journal
- Make meaningful, regular commits; record stage outcomes in the ROADMAP.md work journal.

## AI usage
- Developed with assistance from the Qwen AI assistant (code review, debugging,
  documentation). All scientific decisions, parameter choices and biological
  interpretations are the author's. Please disclose AI assistance in derived work.

## License
- GPL (>= 3). By contributing, you agree your contributions are licensed accordingly.
