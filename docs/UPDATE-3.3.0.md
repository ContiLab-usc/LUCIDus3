# LUCIDus 3.3.0 — what was fixed, what changed, and how faithful it is to the papers

A record of a correctness and parity review of LUCIDus 3.3.0, covering what was found, what
was changed and why, and an assessment of each feature against the two reference papers.

Scope of the review: **missing data, variable selection, bootstrap inference, `summary()`
and plotting**, across all three integration strategies (early / parallel / serial) and both
outcome families (continuous / binary).

The two references, and what they actually cover:

- **RJ-2024-012** (Zhao, Jia, Goodrich, Conti, *The R Journal* 16/2, 2024) — the
  three-strategy framework, BIC (Eq 13), penalized BIC (Eq 18), the three L1 penalties
  (Eqs 14–17) and nonparametric bootstrap CIs (Eqs 19–20). It states on p.11 that for a
  LUCID in parallel or in serial model *"the features of variable selection, constructing
  confidence intervals (CIs) based on bootstrap resampling, and plotting are not yet
  available"*.
- **vbae123** (Jia et al., *Bioinformatics Advances* 4(1), 2024) — the missing-data
  mechanism: the list-wise likelihood partition (Eqs 11–13 there) and sporadic
  integrated imputation after Zhang et al. (2021), in which missing cells are treated as
  parameters updated inside the EM loop. It derives this for a **single** omics block `Z`
  and a **continuous** outcome, and never uses the words early, parallel or serial.

Everything this release does with selection, bootstrap or plotting **for parallel and
serial** is therefore the package's own extension rather than published method. That
distinction is carried through section 3 explicitly, because it determines how much weight a
reader should put on each result.

---

## 1. Defects found and fixed

Each entry gives the symptom, the cause, the measurement that established it, the fix, and
how it was verified. Ordered by severity.

### 1.1 Wrong numbers reported to the user

**`boot_lucid()` reported a throwaway refit's estimates for parallel and serial fits.**
`boot::boot()` derives `t0` by calling the statistic on the unpermuted rows, which refits
the model under a fresh seed and can land on a different local optimum. Only the early
branch replaced it (`bootstrap$t0 <- ...` appeared exactly once in `R/boot_lucid.R`), so for
parallel and serial the `estimate` column of every CI table came from that refit **and**
`boot.ci(type = "norm")` centred every interval on it (`2*t0 - mean(t)`).

*Evidence.* On one two-stage serial fit the published transition coefficient was `9.5698`
where the model's own `res_Beta[2, "G1"]` is `9.7627`. On a two-layer parallel fit with
`init_par = "random"`, the cluster-to-outcome effects were reported as `-0.0856` and
`1.0879` against the model's `0.9897` and `0.3401`.

*Fix.* All three branches now take `t0` from the supplied model, reusing the template each
branch already builds from it. A new `assert_boot_t0()` errors if that extraction yields
nothing usable, instead of returning a silent table of `NA`s.

**Bootstrapping a selection-refit fit described a different model.** `lucid()` refits on the
surviving features and then restores the tuned penalties on `$Rho` for reporting;
`boot_lucid()` read that same field, concluded the model was penalized, warned, and refit at
zero penalty on whatever `G`/`Z` it was handed — the **full** feature set.

*Evidence.* With `Rho_G = 0.05` the fit had 4 exposures and `summary(fit)` printed 4, while
`summary(fit, boot.se = b)` printed **10**, with different point estimates (exposure1:
`0.5942` in the fit, `0.6052` in the CI table).

*Fix.* `$Rho` now means "the penalty that was tuned" and the new `$Rho_fit` means "the
penalty the returned estimates were produced under" (zero after a refit).
`get_model_rho_values()` reads `$Rho_fit`, and the bootstrap data is narrowed to the fitted
feature set from `$selection`.

**`align_replicate_serial()` used ≥3-stage replicates completely unaligned.**
`perms[[s]] <- NULL` *deletes* a list element and shortens the list; the consumer indexes
`perms` positionally, so it read the wrong stage's permutation or ran off the end. A
`tryCatch` at the call site swallowed the resulting error, so the replicate was still used —
with arbitrary cluster labels, re-introducing exactly the label-switching contamination the
alignment exists to remove.

*Evidence.* With mock stages whose cluster match cannot be computed: `n_stage = 2` fine,
`n_stage = 3` and `4` → `subscript out of bounds`. R's semantics confirm the cause
(`x <- vector("list", 3); x[[2]] <- NULL; length(x)` is `2`).

*Fix.* `perms[s] <- list(NULL)`, and alignment failures now warn instead of being swallowed.

**`f.binary.parallel()` mixed two models in one table.** It took the `gamma` column from the
model and only the *bounds* from the bootstrap, so the printed estimate and the interval
around it could come from different fits, and any row whose name failed to match became an
all-`NA` line. It now consumes the CI table whole, as `f.binary.early()` and
`f.normal.parallel()` already did.

**Replicate validity was all-or-nothing per replicate.** One structurally unresolvable cell
(`normalize_parallel_beta()`/`normalize_parallel_mu()` `NA`-fill deliberately) marked *every*
replicate invalid, producing an all-`NA` table plus the misleading "Only 0 valid bootstrap
replicate(s) remain". Validity is now assessed per parameter.

### 1.2 Crashes and misleading errors

**A one-stage serial `summary()` crashed.** `seq.int(2, n_submodels)` with one submodel is
`c(2, 1)`, so the loop ran with `i = 2` and dereferenced `submodels[[0]]`: *"attempt to
select less than one element in get1index <real>"*. Fixed with `seq_len(max(0, n - 1)) + 1`,
and the same pattern fixed in `build_serial_transition_labels_boot()`.

**An omics feature with no observed value was reported as a tuning failure.** The LOD
initializer deliberately leaves such a column `NA`, `check_na()` only warns above 50%
missing, so `mclust` received `NA` and failed with *"missing value where TRUE/FALSE
needed"* — which `tune_lucid()` then reported as *"LUCID model fails to converge given
current tuning parameters"*, pointing the user at the penalty grid instead of at their data.
Reproduced for all three strategies. A validation pass now rejects it before tuning, naming
the offending column, and `tune_lucid()`'s all-candidates-failed message distinguishes a
structural data problem from non-convergence.

**An omics block with a single feature failed deep inside the EM.** LUCID clusters a
multivariate omics profile, so one feature gives the model nothing to find structure in;
`mclust` also reports one-column data in a univariate form -- model names `"E"`/`"V"` rather
than `"VVV"`/`"EII"`/..., means as a length-*K* vector instead of *M* x *K*, variances as
`sigmasq` instead of an *M* x *M* x *K* `sigma` array -- which the EM does not consume. Such
a block was nonetheless accepted, and failed with `"subscript out of bounds"` raised inside
`mclustBIC` at initialization, or `"incorrect number of dimensions"` several iterations
later, both surfacing through the same *"fails to converge given current tuning parameters"*
wrapper as the defect above, and again pointing the user at the penalty grid rather than at
the shape of their data.

This is not a degenerate-input edge case. Variable selection refits on the surviving
features (§1.4), so any penalty strong enough to leave one feature in a block reaches it --
which is how it was found: it broke `lucid()`'s own documented selection example under
`R CMD check`.

**The resolution is to refuse it, not to support it.** A one-feature omics block is not a
dataset LUCID can cluster, so `check_omics_estimable()` now rejects it on input, naming the
offending layer or stage -- by name where the block is named -- and stating the requirement.
Correspondingly, a penalty that would leave fewer than two features is treated as a
degenerate selection: the existing all-features fallback applies at a minimum of two rather
than one, warns that the penalty is too large, and records the outcome in `$selection` as
degenerate rather than as "nothing was dropped". Exposures keep a minimum of one, since `G`
is not clustered. Pinned in `tests/testthat/test-single-feature-omics.R`.

An earlier pass made the univariate case fit instead, by normalizing the mclust
representation at the five sites that consume it. That was withdrawn: a one-feature omics
block is not meaningful input for this model, so accepting it would have added a supported
shape with no statistical interpretation, and the clear error is the better contract.

**A degenerate selection was recorded and then never read.** When a penalty retains too
little to fit, the model is refit on the whole block — the only sensible fallback, and
§1.4 records it as `degenerate_G`/`degenerate_Z` rather than overwriting the mask. But
nothing read those flags, so the mask (which describes what the *penalty* did) was presented
as if it described the fitted model:

| At `Rho_G = 0.2` on `sim_data` | |
|---|---|
| `fit$selection$degenerate_G` | `TRUE` |
| `get_selected_G(fit)` | **0 of 10 `TRUE`** — reads as "no exposure was selected" |
| `ncol(fit$res_Beta) - 1` | **10** — the fit used every exposure |
| Warning | none |
| `summary()` | no mention; it set a `degenerate` attribute nothing consumed |

So the accessor contradicted the object it came from, silently. Now: `get_selected_G()` and
`get_selected_Z()` warn and set `attr(, "degenerate")`, `summary()` prints a note under the
selection counts, and the warning names **the largest penalty that would have retained
something** — for exposures that is exactly `glmnet`'s own `lambda[1]` (0.132 here), so it is
free to compute and turns trial-and-error into one number. Degeneracy is also recorded
**per block** now (`degenerate_Z_blocks`), so a two-layer model says *which* layer was
degenerate; asking for a clean layer no longer warns about its sibling. The scalars are
unchanged, so nothing that already read them breaks.

### 1.3 Spurious warnings

**Every penalized parallel fit warned "this indicates a numerical problem".** The parallel
EM's convergence and dip checks used the *unpenalized* log-likelihood while its M-step
maximized the penalized one, so the warning fired on iteration after iteration for a
decrease that is simply what penalization does. The loop now ascends a penalized objective
(`parallel_penalty_value()`, penalizing the **precision** as `glasso` does — the dead
accounting inside `Mstep_XtoZ()` penalized the covariance and was never read), and
`fit$likelihood`/`loglik_trace` remain the observed-data value.

Where a dip past the tolerated slack does occur, the message now says what it means: under a
plain EM step the objective cannot decrease, so a drop is a genuine numerical problem; under
sporadic missingness or a penalty the imputation step is a majorization and the penalized
mean/covariance updates are approximate maximizers (`est_mu()` is a single coordinate
sweep), so a bounded decrease is expected. It is also reported **once per fit** with a total,
rather than up to 500 identical warnings.

### 1.4 Parity gaps between the integration strategies

**Variable selection followed one contract only for early.** `lucid()`'s
`flag_select_G`/`flag_select_Z` were declared inside the early branch, so a penalized
parallel or serial fit returned the penalized candidate straight from `tune_lucid()` — i.e.
coefficients **shrunk toward zero**, presented as point estimates, with nothing recording
which features had been dropped.

*Evidence.* With `Rho_Z_Mu = 40, Rho_Z_Cov = 0.4`, a parallel fit's layer-1 means came back
at `-0.798` where the unpenalized value is `-1.006`, and a second layer was zeroed entirely.

*Fix.* A shared select → unpenalized-refit → record pipeline (`R/selection_refit.R`) for all
three strategies, carrying the tuned fit's `init_omic.data.model`, `init_impute`,
`init_par`, `n_starts` and `outcome_penalty` into the refit.

**`get_selected_G()`/`get_selected_Z()` reported "nothing was dropped".** They read
`$select`, which after the refit describes the *reduced* dimensions and is all `TRUE`. On a
fit that kept 4 of 10 exposures they returned 4 `TRUE`s, and the 6 dropped exposures simply
vanished. `$selection`, the honest record in the original feature space, had **no readers
anywhere in the package**. They now prefer it, as does `summary()`'s selection overview —
which consequently reports `4 / 10` where it used to report `4 / 4`.

**A penalty that selected nothing was recorded as success.** `lucid()` fell back to using
every feature and overwrote the record with an all-`TRUE` mask, indistinguishable from "the
penalty dropped nothing"; the only signal was a `cat()` gated on `verbose_tune`. It now warns
and records `degenerate_G`/`degenerate_Z`.

**Serial could not tune penalties at all** — `stop("Tune LUCID in serial can't tune for
multiple regualrities for now!")`. A serial grid now crosses the `K` candidates with the
penalty combinations, and the serial tuning table gained the named `K`, `Rho_G`, `Rho_Z_Mu`,
`Rho_Z_Cov` and `BIC` columns its own documentation already promised.

**The two `selectZ` criteria disagreed.** Early tested whether a feature's cluster means
*differ* (`diff(range(mu)) > 0.001`), parallel whether each cluster's mean is *non-zero*. A
feature with identical but large means was therefore deselected by early — and dropped from
its refit — although the penalty had not shrunk it. Eq 18 defines `D_Z` as the variables
"whose effect estimates are 0 across all latent clusters", so early now uses the zero rule
too. **This changes which features an early penalized fit drops in that one case.**

**`plot()` raised an error for parallel and serial.** Both methods now draw diagrams; see
sections 1.5 and 4.

**Missing-data reporting reached parity.** `check_na()` gained a `"serial"` option (it was
an error before) and labelled, muffleable warnings; a parallel fit's `missing_summary` gained
the cross-layer view `check_na()` computes but no fit ever reached; a serial fit gained
`carried_forward`; and a fit now scores its own imputation via
`check_imputation_quality()`, which was exported but never called.

**`fit$Z` meant two different things.** The fitted (imputed) omics for early and parallel,
the raw input with every `NA` intact for serial. A serial fit now stores its per-stage fitted
blocks, so strategy-agnostic code no longer has to know which.

### 1.5 The serial Sankey's mixed columns

A Sankey assigns each node a column from the longest path into it, and `networkD3` exposes
no way to override that — no `nodeAlign`/`nodeDepth` argument, and it rebuilds its node frame
as `name` (+ `group`) only, dropping any extra column. In a serial chain stage *s*'s omics
features therefore sit at the same depth as stage *s+1*'s **clusters**.

*Evidence.* On the published 6-stage, 2-layer figure (68 nodes), five of the eight columns
each held 6 omics leaves beside 4 cluster nodes.

*Fix.* `plot.lucid_serial()` gained `omics`. Four layouts are available, and the
**default is `"none"`**: the pathway alone, `G → X1 → … → Xm → Y`, one kind of node per
column. That is the structure a serial model exists to express and the one a Sankey can show
unambiguously; the omics arm belongs to `plot_cluster_omic_profile()`, which ranks each
stage's features by how strongly they separate its clusters. `"aggregate"` brings the omics
back as one node per stage and layer in a terminal column (68 nodes → 44, no mixed column,
tallest column 13 rather than a 37-node wall), `"features"` keeps every feature, and
`"per_stage"` is the original mixed-column layout.

Serial figures also default to `link_scale = "within_block"`, unlike every other method.
Raw widths are effectively never readable for a chain: the transition coefficients regress
on a posterior probability confined to `[0,1]` and so run **73×** the largest exposure
effect on the package's own example data (max/median width spread 72.5), leaving one fat
link and a row of hairlines. Within-block scaling brings the spread to 1.0 and removes the
warning. `plot.early_lucid()` keeps `"raw"` because it matches the published R Journal
figure, and `plot.lucid_parallel()` keeps it because its blocks are already comparable.

Fixing it exposed a second defect of the same kind. Stage *s*'s predictor is the vector of
stage *s-1*'s **non-reference** cluster probabilities, so a reference cluster has no
transition coefficient and hence no outgoing transition link; once the omics leaves were
pushed right, `networkD3`'s rule *"if all my targets are sinks, I belong near the right
edge"* dragged every reference cluster out of its own stage and piled 14 of them into one
column, splitting each stage's clusters across two columns. The fixed-at-zero contribution is
now drawn as a zero-width link, so each stage's clusters stay together.

---

## 2. Errors and misjudgements in this review itself

**One reported finding was wrong.** I reported that a serial model's transition coefficient
was being dropped from the bootstrap CI table. It never was — my probe piped output through
`tail`, which cut the row. Verified afterwards on both the released and the fixed build:
`summary(fit, boot.se = b)` prints `Stage1.cluster2.cluster2` in both. The same comparison is
what established the genuine `t0` defect in §1.1, so the mistake was not harmless to the
narrative: it briefly attributed two distinct problems to one cause.

**A second reported finding was wrong, and it was wrong the same way as the first.** I
reported that `Rho_G` maps non-monotonically onto `glmnet`'s penalty scale, citing "6
exposures survive at `Rho_G = 0.02` but **all 10** at `0.2`". Those 10 were not survivors.
They were the *degenerate fallback*: when a penalty zeroes every exposure,
`refit_on_selected()` refits on all of them by design, and the pre-3.3.0 code wrote that
all-`TRUE` fallback mask into the record. I read the fallback as a selection. Measured
properly, with the flag consulted:

| | |
|---|---|
| End-to-end, `Rho_G` 0.01 → 1 | 6 → 5 → 4 → 4 → 0 → 0 → 0, every zero flagged `degenerate_G` |
| Along `glmnet`'s own `lambda` path | 10 → 8 → 7 → 5 → 4 → 4 |
| Single-`lambda` call vs. warm-started path fit | identical counts; coefficients agree to 2.6e-5 |

Both monotone, and the single-`lambda` `glmnet()` call that I had flagged as a latent
robustness risk reproduces the path solution to five decimals — so it was left exactly as it
was. `Rho_G = 0.2` simply exceeds this data's `lambda_max` (0.132): correct lasso behaviour,
communicated badly. The irony is that the fix I had already shipped — recording
`degenerate_G` instead of overwriting the mask — is what made the measurement possible, and
I still misread it. **What the investigation did find** was a real defect, and a worse one
than the mapping would have been: the degenerate flag was recorded and then never read, so
`get_selected_G()` returned all-`FALSE` for a model that had used every exposure, silently.
That is fixed in §1.2, and the monotonicity I asserted in prose is now a test, which is what
should have been there to begin with.

**Two regressions were introduced while fixing others**, both caught by the suite rather than
by inspection:

- a non-finite `res_Beta$penalty`, from seeding a per-layer penalty vector with `NA`;
- serial `fit$Z` losing its stage names, which `plot_cluster_omic_profile()` titles panels
  from — four plot tests failed because of it.

**A latent defect was made reachable before it was found.** Single-feature omics blocks
never worked (§1.2), but nothing in the released package routed to them. The selection
refit of §1.4 does, so that change turned a dormant limitation into a live failure -- and it
was the example I wrote for it that exposed this, under `R CMD check` rather than under the
test suite, which had no single-feature case at any point. The sequence is the lesson: the
refit should have been accompanied by a test on the narrowest block it can produce.

My first fix was also the wrong one. I made the univariate case *fit*, normalizing the
mclust representation at five sites, when the right answer was that a one-feature omics
block is not valid input for a model that clusters a multivariate profile. Supporting it
would have committed the package to a shape with no statistical meaning; the rejection in
§1.2 replaced it.

**Documentation was broken and had to be repaired.** Multi-paragraph text added inside
`\value{}`'s `\describe{}` items was indented five spaces, which Markdown reads as a code
block; roxygen wrapped the rest of each item in `\preformatted{}` and escaped its braces,
breaking `estimate_lucid.Rd` and `lucid.Rd` (2 `R CMD check` WARNINGs and a NOTE) until
re-indented.

**One design recommendation was reversed.** The `selectZ` criterion: the first plan proposed
standardising on early's "means differ" rule, and re-reading Eq 18 showed the opposite —
`D_Z` is defined by coefficients being *zero*, which is parallel's rule. The plan was
corrected rather than followed.

**Another design assumption was wrong until simulated.** For the serial Sankey, aggregating
the omics was assumed sufficient on its own. Porting `networkD3`'s `computeNodeBreadths()`
showed an aggregate node still sits at depth 2 beside stage 2's clusters: aggregation and
`sinksRight = TRUE` are both required, and neither works alone.

**The first full suite run after these changes was 75 failures and 2 errors**, against 11,427
passes, and it is worth recording how they resolved because the shape is informative.
Restructuring the two fields that carried an `NA` — the new `carried_forward` (now reported
per transition, so no not-applicable entry exists) and `res_Beta$penalty` — took the count
from 75 to 10: a single package-wide "all fields finite" invariant had been tripped across
many files by those two values. Fixing the serial `fit$Z` stage-name regression cleared 4
more. The remaining 8 failures and 2 errors were tests pinning behaviour this work
deliberately changed: penalized parallel means now being unpenalized after the refit, a
serial submodel's `Rho` now being 0 with the tuned value on `$Rho`, `sig` now reading `"NA"`
rather than `""` for an interval that could not be formed, the serial tuning table's `bic`
becoming `BIC`, and the tuning error text. Each was updated with the reason recorded in the
test, rather than worked around.

---

## 3. Faithfulness to the papers, by feature and model type

### 3.1 What the oracle tests actually establish

The package carries six paper-oracle test files that derive the expected quantity
independently and compare. All **102 assertions pass**. Coverage by equation:

| Equation | Quantity | Oracle coverage |
|---|---|---|
| Eq 2 | joint log-likelihood | yes — `test-paper-equations-oracle.R` |
| Eqs 3/4 | responsibilities and `Q` | yes |
| Eqs 6/7 | `mu`, `Sigma` M-step | yes (responsibility-weighted moments) |
| Eqs 8/10 | `gamma`, `sigma^2` | yes |
| Eq 12 | unsupervised responsibilities ignore `Y` | yes |
| Eq 13 | BIC and the `D` formula | yes |
| Eq 14 | penalized `G -> X` lasso (`glmnet`) | yes — multinomial KKT conditions, residual 3.1e-4 |
| Eq 15 | penalized cluster mean (soft-threshold `est_mu()`) | yes — independent derivation, agrees to 1.3e-15 |
| Eq 16 | penalized covariance (`glasso`) | yes — graphical-lasso KKT conditions, equality exact |
| Eq 17 | sporadic integrated imputation | yes — and that the closed form *is* the optimizer, not merely as good |
| Eq 18 | penalized BIC subtracts one per deselected variable | yes |
| Eqs 19/20 | bootstrap normal and percentile CIs | yes — hand-computed to `1e-6`, **early model only** |
| Eqs 22/23 | list-wise likelihood partition | yes — recovery without imputing absent rows; listwise rows stay excluded |
| Eqs 24/25 | parallel likelihood over joint states | yes — enumerates every joint state |
| Eq 26 | serial likelihood as the sum of stage likelihoods | yes — `test-serial-select-and-likelihood.R` |

The derivations are still concentrated on the **early** model, and Eqs 19/20 are checked
there only. The penalized M-steps, previously the thinnest evidence in the package, are now
covered:

- **Eq 14 and Eq 16 are solved by external optimizers** (`glmnet`, `glasso`), so
  recomputing them would only re-run the same library. The oracle is instead the optimality
  condition each equation asserts, which is independent of the algorithm that found the
  solution and is what "this is the penalized maximizer" means: for the lasso,
  `|grad| = λ·pf` on the active set with the matching sign and `|grad| ≤ λ·pf` off it; for
  the graphical lasso, `W·Θ = I` with `|W − S| ≤ ρ` off-diagonal and equality where `Θ ≠ 0`.
- **Eq 15 has a closed form**, so it is checked against a derivation written from the
  objective rather than from the code. One subtlety had to be encoded: `est_mu()` performs a
  single **Jacobi** sweep, updating every coordinate against the incoming `mu` rather than
  against partially-updated neighbours. It is therefore an *approximate* maximizer by
  design — which the package already states in `warn_loglik_dip()` — and a stationarity
  oracle fails against it even at ρ = 0 (measured residual 1.77). Writing that test first
  would have produced a false alarm; the correct oracle agrees to 1.3e-15.
- Each oracle was **mutation-tested**: a wrong λ scale, a perturbed coefficient, a
  sign-flipped soft-threshold and a perturbed `W` are all rejected, with 100x margin over
  the tolerances. That exercise also found that `equality` and the sign condition pass
  *vacuously* when a heavy penalty leaves no active set, so the oracles now report the
  active-set size and the tests assert it is non-empty.

### 3.2 Missing data

| Model | Status |
|---|---|
| early, continuous | **Faithful.** List-wise partition and sporadic Eq 17 both oracle-covered. |
| early, binary | **Extension.** vbae123 derives the continuous case; the binary outcome comes from Peng et al. (2020), and the *combination* with missingness is not in either paper. Covered behaviourally. |
| parallel | **Extension.** Each layer's missingness is handled independently, so a subject missing one whole layer still contributes fully to every other layer's E-step. Verified: with layer 1 missing for 60 of 300 subjects and layer 2 complete, those rows' layer-1 posterior is driven by `G` and `Y` while their layer-2 posterior stays informative. |
| serial | **Extension, with a stated limitation.** Missingness is handled within a stage and **not propagated across stages**: from stage 2 on, a stage's predictor is the previous stage's posterior, and a subject whose omics were entirely missing there still enters with full weight. `missing_summary$carried_forward` now reports how many subjects that affects. |
| all | **Not covered.** MNAR, including values below a detection limit; vbae123 defers these and suggests pre-imputation. |

One consequence worth stating because it affects how reported numbers may be used: under
integrated imputation the missing cells are treated as **parameters**, so once imputed the
density is evaluated at full dimension and `fit$likelihood` is that objective rather than the
observed-data likelihood. It is therefore not comparable across datasets with different
amounts of missingness, and the BIC inherits that (imputed cells are not counted as
parameters and `N` is charged in full). `predict_lucid()` instead marginalises over missing
coordinates, so the same subject's posterior can differ between fit time and predict time.
Both are defensible; they are different, and now documented as such.

### 3.3 Variable selection

RJ-2024-012 p.11 states selection is not available for parallel or serial.

| Model | Status |
|---|---|
| early | **Faithful in form**, with the caveat from §3.1: `glmnet` for Eq 14, the Zhou et al. soft-threshold for Eq 15, `glasso` for Eq 16, and Eq 18's BIC_p oracle-verified — but the three M-step estimators themselves have no oracle test. |
| parallel | **Extension.** The same estimators applied per layer (`penalized_cluster_block()` is shared with early). |
| serial | **Extension.** Applied per stage, with `Rho_G` forced to 0 after stage 1 — correctly, since that stage's "G" is the previous stage's cluster probabilities, not exposures, and there is nothing there for an exposure penalty to select among. |

Known gaps, all documented in `?summary_lucid`: `Rho_Z_Cov` earns no degrees-of-freedom
credit (selection is mean-driven), so tuning it alone can only raise BIC and
`Rho_Z_Cov = 0` wins almost mechanically; Eq 18 subtracts one per deselected variable rather
than its whole block of `K` means and covariance row/column, which is fidelity to the paper
but means penalized fits are charged nearly the full count; the covariance contribution is
charged as the unconstrained `K·M(M+1)/2` regardless of the `mclust` geometry actually fitted
(opt-in correction via `options(LUCIDus.geometry_df = TRUE)`, default unchanged so published
values reproduce); and BIC is **not comparable across `lucid_model`** — early estimates one
residual SD per cluster where parallel estimates one, and a serial BIC sums its stages' own
BICs, paying `log N` once per stage.

### 3.4 Bootstrap inference

RJ-2024-012 p.11 states bootstrap CIs are not available for parallel or serial.

| Model | Status |
|---|---|
| early | **Faithful.** Eqs 19/20 verified against hand-computed intervals to `1e-6`, using the Davison & Hinkley order-statistic convention the paper cites — not R's default `quantile()` type 7, which differs materially at small `R`. |
| parallel | **Extension.** Per-layer cluster-label alignment before coefficients are stacked; each layer's labels permuted independently. |
| serial | **Extension.** Per-stage alignment plus re-referencing of the downstream stage's transition coefficients, since relabelling stage *s* is a linear reparameterisation of stage *s+1*'s predictor columns. |
| all | **Not implemented.** BCa intervals; only `norm` and `perc` are computed. |

Interval quality is covered behaviourally rather than by derivation for parallel and serial:
`test-accuracy-ci-coverage.R` checks ~95% coverage of the truth, that intervals are
well-formed, and that wider confidence levels give wider intervals. Note also that the
normal limits are **bias-corrected** (`boot::norm.ci` centres on `2*t0 - mean(t)`), so they
need not bracket the printed estimate — the method, not an inconsistency, and `summary()`
now says so above its CI tables.

### 3.5 Cluster labelling

A mixture model's labels are arbitrary, so the package fixes them: the clusters feeding the
outcome model are ordered by **increasing outcome level**, and every cluster-indexed block is
permuted with them. This is not in either paper — it is a reporting convention the package
adopts so that "cluster 2" means the same thing across a summary table, a figure and a
bootstrap interval.

Verified across **all three model types × both outcome families × {no, sporadic, list-wise}
missingness** (18 combinations), plus through the bootstrap:

| Property | early | parallel | serial |
|---|---|---|---|
| ordered by increasing outcome level | yes | per layer's additive effect | at the final stage |
| reference cluster's assignment coefficients exactly 0 | yes | yes (`effects[1] = 0`) | yes |
| outcome intercept *is* the reference cluster's level | yes | absorbs the summed reference effects | yes |
| posterior recomputed from stored parameters reproduces `inclusion.p` (complete data) | yes | yes | yes |
| responsibilities and `mu` permuted together, incl. under missingness | yes | yes | yes |

The last row is the one that matters. Ordering and rebasing are visible by inspection; what is
not is whether `beta`, `mu`, `Sigma`, the outcome parameters, the responsibilities and the
per-cluster `selectZ` were permuted *together*. Recomputing the posterior from the stored
parameters via `predict_lucid()` and requiring it to match the fit's own `inclusion.p` catches
any block left behind — which is the classic "right estimate, wrong label" failure.

**Missingness needs a different oracle.** The posterior-reproduction check above cannot be
used when omics values are sporadically missing: `predict_lucid()` marginalises over the
missing coordinates while the EM fit integrates an imputation (Eq 17), so the two disagree
*by design* — see §1.1. The permutation question still has to be answered there, so the
oracle under missingness is the M-step identity itself (Eq 6): responsibility column *k* must
be the weighting that produces `mu` row *k*, with list-wise-missing rows excluded. Scored
against a deliberately swapped permutation across all 18 combinations, the aligned residual
is **50x to 11,000x** smaller than the nearest mismatch (a mismatch lands on the
between-cluster separation, ~4.7 on the test data, while the aligned residual converges to
1e-3 or below). Pinned in `test-label-switching.R` as a ratio rather than an absolute
tolerance, since the test's fits are iteration-capped for speed.

An upstream serial stage has no outcome to order by, so it is ordered deterministically by its
omics cluster means instead; that keeps labels reproducible across seeds, and the downstream
stage's transition coefficients are re-referenced when an upstream stage is permuted.

**Bootstrap.** Each replicate is an independent refit, relabelled by its own outcome ordering,
then permuted onto the reference fit's labels by posterior overlap. Measured on the test data,
the strongest cluster contrast keeps its sign in **100%** of replicates (early, both families);
the weakest keeps it in 65–78%, and that is ordinary sampling noise rather than switching —
a near-null contrast crosses zero on its own. Label switching would flip the *large* effects
just as often as the small ones, and it does not.

**What was actually wrong here.** Nothing in the behaviour. The gap was coverage: before this
release the invariance checks ran on the early model with a continuous outcome only, so nothing
guaranteed the contract held for parallel, serial, or a binary outcome. Those cases are now
asserted in `tests/testthat/test-label-switching.R`.

### 3.6 `summary()`

Not a paper object; a reporting layer. It is faithful where it reports paper quantities —
BIC per Eqs 13/18, the Eq-26 sum for serial — and the review's changes were about provenance
rather than formulae: one source per table, `sig` distinguishing "no interval could be
formed" from "not significant", the confidence level stated, the intercept row's `exp()`
labelled as a baseline odds rather than an odds ratio, and the residual SD(s) of a continuous
outcome printed at all (they are charged in the BIC and were shown nowhere). Serial summaries
gained the `model_info$K` and `model_fit$n_parameters` the other two already reported.

---

## 4. The plotting extension, and how robust it is

RJ-2024-012 p.11 states plotting is not available for parallel or serial. `plot.early_lucid()`
reproduces the paper's Sankey; **`plot.lucid_parallel()` and `plot.lucid_serial()` are new
and unpublished.** This is the newest and least battle-tested code in the release, so:

**What it rests on.** `networkD3` 0.4.1 bundles a pre-`nodeAlign` fork of the legacy
`d3.sankey` (declared version 1.0; its d3 4.9.1 bundle contains no sankey code at all). Only
two topological alignment modes exist, node columns cannot be set explicitly, and any extra
column added to the node frame in R is dropped before reaching JavaScript. That is a hard
ceiling on layout quality and the reason the serial fix had to change the link graph rather
than the layout.

**Where it is solid.**

- Node types are G / X / Z / Y by construction, link width is `|effect|` and link colour the
  sign — asserted, not assumed.
- Exercised across early, parallel and serial; both outcome families; uneven `K`; 1–6
  layers; 2–6 stages; unsupervised fits; and serial chains containing parallel stages.
- The layout contract is pinned by tests that recompute node columns with
  `.sankey_columns()`, a port of the renderer's own `computeNodeBreadths()` plus
  `moveSinksRight()` — including that no column mixes clusters with omics, that only
  exposures occupy the leftmost column, and that a parallel fit's clusters share one column.
- The published HTML is audited the same way: every figure in `docs/` was re-measured after
  rendering, not just checked for absence of errors.

**Where it is fragile — and this is the part to read before using a figure in a paper.**

- **Link widths are not comparable across coefficient blocks.** Exposure-to-cluster links are
  multinomial log-odds, cluster-to-omics links are cluster means, and a serial model's
  transitions are regressions on a posterior probability confined to `[0,1]` — on the
  package's own example data the largest transition is **78×** the largest exposure effect
  and 53× the median link. `plot()` warns past a 20-fold spread. Early and parallel default
  to `"raw"` (the published convention, and their blocks are comparable); **serial defaults
  to `"within_block"`** precisely because raw is unreadable there. Width then means
  "relative within its block", not an absolute effect size.
- **The aggregate omics link is a derived summary, not a coefficient** — each cluster's
  largest mean in absolute value, with that feature's sign. It answers "how strongly does
  this block separate the clusters", not "what is the effect on feature *j*".
- **Label density at scale.** The 6-stage × 2-layer figure has 24 cluster nodes with labels
  up to 23 characters at `fontSize = 7`; readable, but near the limit.
- **The layout depends on undocumented engine behaviour.** Both the `sinksRight` sink-pushing
  rule and the longest-path column assignment are implementation details of a vendored
  `sankey.js`; an upstream `networkD3` change could alter the figure without any change here.
- **Nothing tests the rendered geometry.** The tests verify the link *graph* and a port of the
  column algorithm; there is no headless-browser check, so a purely visual regression — node
  overlap, label collision, a mis-scaled viewBox — would not be caught.

For per-feature reading of the omics arm, `plot_cluster_omic_profile()` remains the better
tool: it ranks features by separation and shows a signed heatmap per layer or stage, and
`omics = "none"` exists precisely so the Sankey can defer to it.

---

## 5. Verification, and what remains open

**Verification.** Full suite 449 files / **11,774 assertions passing, 0 failures, 0 errors,
0 skips**; `R CMD check --as-cran` reports **no errors and no warnings**, and 2 NOTEs, both
environmental: the installed size (8.1 Mb, 6.9 of it the rendered vignettes) and "unable to
verify current time". The PDF-manual stage is skipped on this machine, where the LaTeX
install is the wrong architecture and `pdflatex` fails on a one-line document
(`kpsewhich: Bad CPU type in executable`) -- so it reports nothing about this package; see
the open items below. All five vignettes knit and are republished to `docs/`, and `LUCIDus-manual.pdf` is rebuilt.

**Building the manual on this machine.** `PATH` must put TinyTeX
(`~/Library/TinyTeX/bin/universal-darwin`) ahead of the x86_64 MiKTeX shims in `~/bin`, which
cannot execute on arm64 without Rosetta 2, and `R_RD4PDF` must select Latin Modern:

```
PATH="$HOME/Library/TinyTeX/bin/universal-darwin:/usr/local/bin:$PATH" \
  R_RD4PDF="lm,hyper" R CMD Rd2pdf --force --output=LUCIDus-manual.pdf LUCIDus-3.3.0
```

The `lm` option matters only here: it avoids `cm-super`, which this frozen TeX Live 2024
cannot install from a 2026 repository. CRAN's machines have `cm-super`, so the default
`times,inconsolata,hyper` is fine there and nothing in the package depends on this choice.

The paper equations are checked against independent
reimplementations in `tests/testthat/test-paper-equations-oracle.R` (36 assertions, built on
the `o_*` oracles in `helper-oracle.R`, which nine further test files also draw on).
Regression tests for every P0/P1 defect above live in
`tests/testthat/test-audit-2026b-provenance-and-parity.R`, and the cluster-labelling contract
of §3.5 in `tests/testthat/test-label-switching.R`.

**Open items**, carried forward rather than silently closed:

1. ~~**Eqs 14–16 have no oracle coverage**~~ — **closed.** All three are now checked against
   the optimality conditions or an independent derivation, and the oracles are
   mutation-tested so they demonstrably fail on a wrong answer. See §3.1 for what each one
   asserts and for the Jacobi-sweep subtlety that makes a stationarity test the wrong oracle
   for Eq 15. What remains genuinely uncovered is narrower: Eqs 19/20 are still verified on
   the early model only. (An earlier draft listed "`Rho_G` → `glmnet` `lambda` is
   non-monotone" as this item. That finding was wrong and has been withdrawn — see §2.)
2. **BIC caveats** (§3.3) — **resolved as documented contract, not changed.** All three were
   re-examined and all three stand, now with tests holding them in place and with the basis
   printed next to the number:
   - `Rho_Z_Cov` earning no df credit **is Eq 18**, which defines the penalized BIC as
     `D − D_G − D_Z`: a credit per deselected *variable*, never per covariance entry.
     Crediting glasso sparsity would be an extension beyond the paper and would shift which
     candidate tuning selects, so it is pinned by a test that sparsifies the precision matrix
     and asserts the count does not move.
   - the geometry-aware covariance count stays **opt-in** (`options(LUCIDus.geometry_df)`),
     so previously reported BIC values reproduce exactly; both paths are now tested, as is
     the rule that a penalized fit always uses the unstructured count.
   - **not comparable across `lucid_model`** is now stated where the number is printed:
     `summary()` writes a `basis:` line naming Eq 13, Eq 18 or Eq 26, the covariance count in
     force, and the incomparability. No BIC value changes.
3. ~~**`LUCIDus-manual.pdf` is stale**~~ — **closed.** The diagnosis was wrong: the machine
   has a working LaTeX. It is arm64 with no Rosetta 2, and `~/bin` holds shims onto *x86_64*
   MiKTeX binaries ahead of everything else on `PATH`, so R reached a toolchain that cannot
   execute at all (`kpsewhich: Bad CPU type in executable`). A universal TinyTeX was present
   the whole time. Two things were needed: put TinyTeX first on `PATH`, and build with
   `R_RD4PDF="lm,hyper"` so the T1/TS1 typewriter glyphs come from Latin Modern, which is
   installed, rather than from `cm-super`, which is not (and which this frozen TeX Live 2024
   cannot fetch from a 2026 repository). The manual is rebuilt, and `R CMD check` now runs
   its PDF stage instead of skipping it. See §5's build recipe.
4. ~~**No rendered-geometry testing** for the Sankey figures~~ — **closed, and it found a
   defect.** `V8` runs networkD3's own bundled `d3.sankey` fork headlessly, so the layout can
   be driven without a browser (`Suggests: V8`; the tests skip when it is absent). The tests
   confirm that `.sankey_columns()` — the R port four existing layout tests rest on, and which
   nothing had ever validated against the shipped JavaScript — reproduces the rendered column
   structure exactly, for early, parallel and 2-, 3- and 4-stage serial fits.

   **What it found:** a reference cluster rendered at `y = NaN`. `d3.sankey` positions a node
   at the value-weighted mean of its neighbours and does not guard a zero denominator, so a
   node whose entire inflow is zero — exactly a reference cluster, whose assignment
   coefficients *are* the reference level — divides 0 by 0. The `NaN` then propagates through
   the relaxation passes: in a four-node reproduction, three of the four nodes ended up at
   `NaN`. This was introduced in 3.3.0 by keeping zero-magnitude links so reference clusters
   retain their inflow (§1.5); before that they had no inflow at all and d3 skipped the
   relaxation. Fixed by flooring exact zeros to 1e-9 of the largest width — sub-pixel on any
   canvas, and enough to make the averages well defined. Pinned by a test asserting every
   node has a finite position in every omics mode.

   Still out of scope: this exercises the **layout engine**, not SVG rendering — fonts,
   labels, colours and path geometry are not checked, and absolute coordinates depend on the
   canvas size the browser supplies.

---

## 6. Initialisation: automatic geometry selection, and a collapsing start

Added after §1–§5, from a simulation study that generated data with known clusters and
scored what `mclust` handed LUCID *before* EM took its first step. Two failures, one in
**where** EM starts and one in **what geometry it estimates**, plus three defects that
blocked fixing either.

### 6.1 The hierarchical start collapsed at high dimension

`Mclust()` seeds EM from model-based agglomerative clustering under `VVV`, guarded only by
`if (n > d)` — which protects the strictly singular case and nothing else. Well inside
`n > d`, measured at n = 800 and d = 75, the agglomeration puts ~90% of subjects in one
cluster before EM begins, and EM then polishes the degenerate partition. Minimum cluster
proportion was **0.101** at 75 features and **0.129** at 150, against **0.426** and
**0.487** once fixed.

LUCID now supplies its own `EII` agglomeration. `mclust.options(hcModelName = )` cannot be
used for this from package code: mclust's `.mclust` binding is locked unless the package is
attached, which a package must not do. Passing `initialization = list(hcPairs = )` is the
stateless equivalent and was verified to give identical results.

**This was also a severe performance bug.** A parallel fit with 50 features per layer under
`"EEI"` ran **25,198 s — 7.00 hours** — and returned normally, where the same cell under
`"VVV"` took 2.48 s. Not slow arithmetic: from a degenerate partition the EM could not meet
`tol` and burned restarts up to `max_tot.itr`. It now converges in **2 iterations and
0.98 s** with no restarts, at identical settings.

### 6.2 `init_omic.data.model` defaults to `"auto"`

The old fixed `"EEV"` estimates an orientation per cluster: 2,500 covariance parameters at
50 features, 10,000 at 100. With six informative features among 50 at N = 600, early
integration recovered clusters at ARI **0.239** under `EEV` against **0.980** under
`"auto"`; at 100 features, **0.024** against **0.987**. `EEV` is not uniformly bad — a
parallel fit splitting 50 features into two 25-feature layers keeps it estimable and scores
0.987 — it fails exactly where it is unidentifiable.

`"auto"` BIC-selects **per omics layer** among mclust's full model set less the geometries
that layer's `n` and `d` cannot identify (`nVarParams > n/2`). It is strictly better than
`init_omic.data.model = NULL`, which it does not replace: across spherical, AR(1) and
cluster-varying truths at K = 2 and 3 and dimensions 8–100 the two select the **same
geometry in every case**, and `"auto"` is up to **1,923×** faster (0.03 s against 55.8 s at
50 features). A hand-picked shortlist was tried first and rejected — on AR(1) data at K = 3
the BIC-optimal geometry is `VVE`, which no short ladder contains.

The old API is untouched; only the unspecified default changed. `"EEV"` reproduces the
previous behaviour exactly.

### 6.3 Three defects that had to be fixed first

- The early path stored the **argument** rather than mclust's selection, so a vector reached
  `mclust::mstep()` and failed with *"EXPR must be a length 1 vector"*. It also reached
  `fit$init_omic.data.model`, where `summary()` needs one name to count BIC parameters.
- A serial fit echoed the caller's argument instead of the geometry each stage resolved. All
  four `boot_lucid()` paths read that field back to refit, so every replicate would have
  re-selected and bootstrapped a different model than the point estimates.
- The agglomeration was rebuilt per EM restart and per `n_starts`, though it depends only on
  the data. It is now memoised and shared; `hc()` runs once per layer regardless.

### 6.4 An error in this change, found after it was first pushed

The first version supplied `hcPairs` computed on the **full** data. `mclustBIC` subsamples
only when `hcPairs` is absent, so that silently removed mclust's `subset` cap — and
agglomeration is quadratic. Measured on the full data against the 2,000-row subsample
mclust would have used: **21 s vs 1.9 s at N = 5,000, 216 s vs 1.9 s at 10,000, and 1,462 s
— 24 minutes — vs 1.4 s at 20,000**, a 1,067× penalty for any cohort above the cap. The
original commit also claimed this made the start "deterministic rather than seed-dependent",
presenting the regression as a benefit. `robust_hc_pairs()` now honours
`mclust.options("subset")` and returns the subset alongside the pairs; N = 10,000 is back to
1.04 s and the collapse fix is intact.

### 6.5 Figures and the HELIX example

All five vignettes were re-rendered and every embedded figure compared against a pre-change
render. No figure broke: 21 of 23 panels are populated in both, and the two empty ones — the
methylation block of the continuous-outcome HELIX tutorial, as heatmap and bar chart — are
empty in **both**, because that layer's cluster means differ by less than 0.05 either way.

Five panels changed content. The clearest is the miRNA block: before, three features
separated strongly (±1.5) and five were flat; now all eight separate moderately (±0.8) —
what a more parsimonious geometry does, spreading signal across features rather than
concentrating it on a few directions. **`simulated_HELIX_data` carries no latent cluster
truth**, so neither solution can be shown correct on that data. On simulated data that does
carry a truth, automatic selection is equal or better. Anyone using the HELIX tutorial as a
worked example should read its figures as a different, equally defensible solution rather
than a corrected one.

Each HELIX tutorial emits exactly one warning, and both are byte-identical to a pre-change
render — the Sankey link-width spread warning, and the quasi-complete-separation warning for
`|log-odds| > 10` at small N. Neither is introduced here. The vignettes' own status tables
report every registered object `ok` (12 of 12 continuous, 10 of 10 binary), no errors in any
of the five.

### 6.6 Still open

- **Weak-but-nonzero structure at small N is untested.** On *pure noise* at N = 100 with ten
  features per layer, `"auto"` finds small spurious clusters (posterior mass 0.040) where
  the over-parameterised `EEV` returned near-uniform posteriors — BIC ranks `EEV` 11th of 14
  there, so the old behaviour was an artefact of unidentifiability, not a safeguard. Clearly
  structured data is unaffected at every N from 100 to 800 (minimum mass 0.386–0.490,
  accuracy 0.932–0.960). The middle ground — faint real signal at small N — was not measured.
- **The `n/2` identifiability bound is a choice, not a result.** It agreed with unfiltered
  BIC in every cell checked, but that agreement was spot-checked, not established.
- **Sankey diagrams were not visually inspected.** They are `htmlwidget` objects rendered
  client-side, not static images, so the figure comparison above does not cover them; the
  `.sankey_columns()` layout tests in §5 remain the only check.
