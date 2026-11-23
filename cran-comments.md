Package: bGMYC4
Version: 4.3.1
Date: 2026-11-23

Dear CRAN maintainers,

This is a bug-fix update of bGMYC4. The current CRAN version is 4.1.6;
the submitted version is 4.3.1.

The statistical model, likelihood, priors, proposal mechanism and public
API are unchanged. This release fixes implementation and documentation
issues found during a careful review against Reid & Carstens (2012).

Main changes:

1. bgmyc.gibbs()
   - Fixed the Metropolis acceptance guard. A positive overflow (+Inf)
     is no longer converted into a rejection. Only NaN proposals are
     rejected. This restores the intended behaviour for moves with a very
     large log-posterior gain.
   - Added a warning and rounding when a fractional starting threshold
     start[3] is supplied.

2. Default starting threshold
   - bgmyc.singlephy(), bgmyc.multiphylo() and bgmyc.chains() now round
     the default starting threshold to an integer.
   - Previously, for trees with an even number of tips the midpoint of
     the threshold prior could be fractional, e.g. 94.5 for 188 tips.
     Such a value was truncated inside the likelihood and could be
     silently dropped by spec.probmat() / bgmyc.spec(), which tabulate
     integer thresholds using factor(levels = 1:Nnode).

3. plot.interactive.probmat()
   - The heatmap is now built from the 2-D conspecificity matrix
     (z = orderedmat) instead of a long-format vector, which plotly
     cannot reshape reliably into a square heatmap.
   - The colour scale is fixed to [0, 1] using zmin/zmax.
   - Hover labels now state the actual probability bins, e.g.
     "0.05-0.5" and "0.9-0.95", instead of ambiguous "p<0.5" / "p>=0.90".

4. Optional interactive script inst/scripts/bGMYC.R
   - Syntax and portability fixes.
   - Replacement of the recursive clade-tip traversal with a safe
     iterative traversal for hover labels.
   - Removal of personal paths, working-directory changes and
     package-installation calls from executable code.
   - The script remains an optional user-facing example and is not
     executed during R CMD check.

Dependencies:
- Imports are unchanged: ape, parallel.
- Suggests are unchanged.
- No compiled code is included.
- No new external services are used.

Encoding:
- DESCRIPTION declares Encoding: UTF-8.
- Non-ASCII characters are used in comments, user messages and optional
  scripts/documentation.

Local checks:
- testthat suite: all tests passed (230 PASS, 0 FAIL, 0 WARN, 0 SKIP).
- R CMD check --as-cran: 0 errors, 0 warnings, 1 note.
  The note is:
  "checking for future file timestamps ... NOTE unable to verify current time".
  It appears to be caused by the local check environment being unable to
  verify current time; package files are not dated in the future.

Best regards,
Dmitry Karabanov