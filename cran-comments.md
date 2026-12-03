## Resubmission

This resubmits 3.3.1 after the incoming pre-test of 2026-12-03 failed on
r-devel-windows-x86_64 (Debian was OK). The vignette
`lucidus_full_functionality_guide.Rmd` stopped in chunk `parallel-tune` with
"object 'd' not found".

Cause and fix: `tune_lucid(parallel = "snow")` -- the backend the vignette used
on Windows -- sent its fitting closure to socket workers with the data
arguments still unevaluated, so `G = d$G` was evaluated on a worker that has
no `d`. `tune_lucid()` now evaluates its data before dispatch (with a
regression test). In addition, the vignette's parallel-computing chunks and
the parallel `boot_lucid()` example are no longer run during checks, so no
example, vignette or test run on CRAN starts worker processes.

While preparing the resubmission we also corrected the feature-selection
counts printed by `summary()` for parallel and serial models refit after
selection (reporting only; no estimate changes) -- see NEWS.md.

This is an update of LUCIDus 3.2.1 (the current CRAN version); the 3.3.0
changes listed in NEWS.md were not released separately.

## Submission

LUCIDus 3.3.1 merges the 3.3.0 correctness and parity release with fixes for
serial LUCID fitted without the outcome (`useY = FALSE`) and its bootstrap.
The exported API gains arguments only (all with defaults) and one new
function, `boot_lucid_table()`. Changes that alter previously reported
numbers are listed in `NEWS.md` under "Changes in default behaviour":

* For `useY = FALSE` fits, the outcome model is a regression on the posterior
  cluster probabilities (the 3.1.0 estimator); 3.2.0-3.3.0 used a weighted
  estimator that is attenuated towards zero in this setting.
* Clusters fitted without the outcome are labelled by cluster size, so labels
  no longer depend on the outcome attached.
* `predict_lucid()` no longer uses Y for a `useY = FALSE` model.
* `boot_lucid()` warm-starts each replicate from the fitted model by default
  (`boot_init = "default"` restores the previous refits).

The archived package `mix` has been removed from `Suggests`;
`init_impute = "mix"` still works when `mix` is installed and otherwise stops
with an informative error.

Runtime: the new tests are `skip_on_cran()`-guarded like the rest of the
model-fitting suite, and the one new vignette chunk prints an object that was
already fitted.

## Test environments

* local macOS (aarch64), R 4.4.0: `R CMD check --as-cran`
* full test suite with `NOT_CRAN=true`: 12,235 expectations, 0 failures

## R CMD check results

0 errors | 0 warnings | 2 notes (local, including the PDF manual)

* checking installed package size ... NOTE (doc 6.9Mb: rendered vignettes;
  the interactive Sankey vignette embeds plotly.js)
* checking for future file timestamps ... NOTE (unable to verify current time;
  local network restriction)

Under CRAN settings the tests take 34 s, the vignette rebuild 115 s and the whole
check about 4.5 min. The `parallel = "snow"` path was additionally exercised
locally with the data held in the global workspace, as on the failing Windows run.

## Reverse dependencies

One CRAN package suggests LUCIDus: MosaiClusteR 0.1.4. Its `LUCID()` wrapper
calls `estimate_lucid()` and reads `$inclusion.p`. Both are unchanged in
3.3.1: the calls it makes (early with `K = 3` and parallel with a matrix `Y`)
were run against 3.3.1 and return the same structure. The full package was
not checked locally because of its heavy Bioconductor suggests.

## History from the 3.3.0 submission

LUCIDus 3.3.0 is a correctness and parity release. The exported API's signatures are
unchanged; there are two additions to fitted objects (`$Rho_fit`, and `$selection` for the
parallel and serial model types as well as early), one new opt-in option
(`LUCIDus.geometry_df`), and one changed default in a plot method.

Changes that alter previously reported numbers, all documented in `NEWS.md`:

* `boot_lucid()`'s `estimate` column, and the centre of every normal interval, is now the
  supplied model's own coefficient for parallel and serial fits. `boot::boot()` derives `t0`
  by refitting under a fresh seed, and only the early branch replaced it, so parallel and
  serial CI tables reported a throwaway refit's estimates.
* A penalized `lucid()` fit of a parallel or serial model is now refit unpenalized on the
  surviving features, as early already was, so its coefficients are no longer shrunk.
* `get_selected_G()`/`get_selected_Z()` now report in the original feature space (reading
  `$selection` rather than the post-refit `$select`).
* The early model's omics-selection rule changed to "zero in every cluster", matching the
  parallel model and Eq 18 of the method paper.
* `plot()` on a serial model now draws the pathway alone by default (`omics = "none"`) and
  scales link widths within block; the omics arm is available through `omics` or through
  `plot_cluster_omic_profile()`.
* Default BIC values are deliberately **unchanged**; the geometry-aware covariance parameter
  count is opt-in.

`plot()` is implemented for parallel and serial models (both previously raised an error),
`tune_lucid()` accepts a penalty vector for serial models, and several crashes are fixed (a
one-stage serial `summary()`, an omics feature with no observed value, serial bootstrap
alignment at three or more stages).

The runtime profile is unchanged from 3.2.1: the new regression tests are
`skip_on_cran()`-guarded along with the rest of the model-fitting suite, and no vignette
gained a model fit beyond plotting objects that were already fitted.

The notes carried over from earlier submissions below still apply.

## History from the 3.2.1 submission

LUCIDus 3.2.1 was a correctness follow-up to 3.2.0: `boot_lucid()` now aligns
each bootstrap replicate's latent-cluster labels to the fitted model before
combining coefficients, and `summary()`'s bootstrap CI tables gain an
odds-ratio view, scale-honest headers, and the previously-missing intercept /
covariate rows. No user-facing API change; the check profile is unchanged from
3.2.0 (see below).

The notes carried over from the 3.2.0 submission below still apply.

## History from the 3.2.0 submission

3.2.0 did not pass the automated incoming checks on its first uploads. Fixes:

* **Invalid file URI from README.md (`URI: docs/`).** `README.md` is no longer
  included in the package build (added to `.Rbuildignore`); it remains in the
  source repository. There are therefore no README URIs left for the check to
  flag. (Cleared: incoming checks now report Status OK on Windows and Debian.)

* **Overall checktime > 10 min** (44 min, then 13 min, on r-devel-windows).
  Runtime has been cut further:
  - The paper-reproduction vignette (`rjournal_paper_examples.Rmd`), which ran a
    full penalty/K grid search plus 200-replicate bootstraps on real data, has
    been removed from the package.
  - The remaining vignettes cap EM iterations and use small bootstrap sizes
    (`R = 2`).
  - Examples that fit models run on small data subsets with capped iterations.
  - Essentially the whole model-fitting regression suite is marked
    `skip_on_cran()`. Those tests still run in full locally and in CI; only the
    fast oracle, input-validation and tightly-capped smoke tests run on CRAN.

  A local `R CMD check --as-cran` now completes in roughly 2-3 minutes.

## Test environments

* local macOS, R 4.4.0
* win-builder (r-devel) — checked before resubmission

## R CMD check results

0 errors | 0 warnings | 1 note

* checking installed package size ... NOTE
  installed size is about 7Mb, sub-directory `doc` about 6Mb.
  The `lucid_early_sankey_top_omics_tutorial` vignette renders an interactive
  Sankey diagram with `plotly`; the self-contained HTML vignette embeds the
  plotly.js library, which accounts for essentially all of the size.

* On the local check machine only, "checking for future file timestamps"
  (no network to an NTP server) and "checking HTML version of manual"
  (an old system `tidy` that rejects HTML5 `<main>`) also NOTE; neither
  reproduces on current R-hub / win-builder.

## Reverse dependencies

There are no reverse dependencies.
