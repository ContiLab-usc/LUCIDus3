
# LUCIDus Version 3: LUCID with Multiple Omics Data

<!-- badges: start -->

[![CRAN_Status_Badge](http://www.r-pkg.org/badges/version/LUCIDus?color=green)](https://cran.r-project.org/package=LUCIDus)
![](https://cranlogs.r-pkg.org/badges/grand-total/LUCIDus?color=blue)
[![](https://raw.githubusercontent.com/USCbiostats/badges/master/tommy-image-badge.svg)](https://image.usc.edu)
<!-- badges: end -->

This repository contains the source code for LUCIDus Version 3.3.1. The
**LUCIDus** package implements the statistical method LUCID originally
proposed in the research paper [A Latent Unknown Clustering Integrating
Multi-Omics Data (LUCID) with Phenotypic
Traits](https://doi.org/10.1093/bioinformatics/btz667)
(*Bioinformatics*, 2020). The original LUCID conducts integrated
clustering by using multi-view data, including genetic or environmental
exposures, single-layer omics data, and with/without outcome.
**LUCIDus** features variable selection, incorporating missingness in
omics data, visualization of the LUCID model via Sankey diagram,
bootstrap inference, and functions for tuning model parameters. Since
version 3.3.0, **all five of those features work for all three
integration strategies** – early, parallel and serial – for both a
continuous and a binary outcome. (Earlier versions, including the one
described in the *R Journal* paper, restricted variable selection,
bootstrap confidence intervals and Sankey plotting to early
integration.) The missing data imputation mechanism was introduced in
[An extension of latent unknown clustering integrating multi-omics data
(LUCID) incorporating incomplete omics
data](https://doi.org/10.1093/bioadv/vbae123)(*Bioinformatics
Advances*,2024). We then extended the single-omic LUCID model to
multi-omics in this research paper [LUCIDus: An R Package For
Implementing Latent Unknown Clustering By Integrating Multi-omics Data
(LUCID) With Phenotypic
Traits](https://journal.r-project.org/articles/RJ-2024-012/)(*R
Journal*,2024).

**LUCID version 3**, a major update and enhancement from the original
release, implements different integration strategies for multi-omics
data with multiple layers, including LUCID early integration (early
integration), LUCID in parallel (intermediate integration), and LUCID in
serial (late integration). The following DAG illustrates the three
different LUCID models for three integration strategies.

One API note worth knowing up front: `estimate_lucid()` accepts the
per-layer cluster counts as a plain vector, `K = c(2, 2, 2)`, while
`lucid()` requires a list, `K = list(2, 2, 2)`, and errors otherwise
(“For using lucid() for LUCID in parallel, K should be a list!”). The
examples below use whichever form the function they call expects.

<p align="center">

<img src="./figure/fig1-1.png" width="600">
</p>

If you are interested in the integration of omic data to estimate
mediator or latent structures, please check out [Conti
Lab](https://contilab.usc.edu/about/) to learn more.

## Installation

You can install LUCIDus from CRAN with:

``` r
install.packages("LUCIDus")
```

## Workflow

The following figure illustrates the workflow of LUCIDus 3.3.1.
<p align="center">

<img src="./figure/fig2-1.png" width="600">
</p>

## What’s new in 3.3.1

3.3.1 merges the 3.3.0 correctness and parity release with fixes for
**serial LUCID fitted without the outcome** (`useY = FALSE`) and its
bootstrap:

- **Unattenuated outcome effects for `useY = FALSE`.**
  `outcome_method = "auto"` (the default) regresses Y on the posterior
  cluster probabilities when the clusters are estimated without Y. The
  3.2.0-3.3.0 weighted estimator shrank the effect towards zero.
- **Labels that do not depend on the outcome.** Every model or stage
  fitted without Y is ordered by cluster size, with cluster 1, the
  reference, the largest. Fitting the same serial model to several
  outcomes gives identical clusters and labels. `predict_lucid()` also
  no longer uses Y for such a model.
- **Stable, honest bootstrap intervals.** `boot_lucid()` warm-starts
  each replicate from the fitted model (`boot_init = "reference"`),
  aligns labels by posterior overlap, and reports cluster stability per
  stage and layer (adjusted Rand index, size spread, mode switches). It
  also accepts fixed resamples (`boot_indices`) and runs on several
  cores with results that do not depend on the core count.
  `boot_lucid_table()` returns a tidy table of estimates, percentile CIs
  and sign agreement.
- **Separation.** `Beta_ridge` keeps the exposure-to-cluster and
  stage-to-stage coefficients finite when a cluster is almost perfectly
  predicted, and fits flag suspected separation.
- **Selection reported as it was made.** After `lucid()` selects features and
  refits on them, `summary()` of a parallel or serial model reports how many
  of the supplied exposures and omics features the penalty kept (for example
  `2 / 6`), as the early summary and `get_selected_G()`/`get_selected_Z()`
  already did, instead of the refit's own all-selected count.
- **Parallel computing on every platform.** `tune_lucid()` and `boot_lucid()`
  run on several cores with `parallel = "multicore"` (macOS, Linux) or
  `parallel = "snow"` (any platform, including Windows), with the same results
  as a sequential run. `tune_lucid(parallel = "snow")` previously failed when
  the data were given as expressions such as `d$G`.
- **Validated.** In a simulation study (early, parallel, 2- and 3-stage serial;
  normal and binary outcomes; `useY = TRUE` and `FALSE`) the 95% bootstrap
  intervals covered the true values in 92% of 5,550 intervals with negligible
  bias, and the warm start did not narrow them. G-computation
  (`predict_lucid(g_computation = TRUE)`) recovered known exposure effects, and
  `summary()` and `plot()` work for every model type.

A recommended serial workflow:

``` r
fit <- estimate_lucid(lucid_model = "serial", G = G, Z = Z, Y = Y, K = K,
                      CoG = Cov, CoY = Cov, family = "normal", useY = FALSE,
                      Beta_ridge = 0.05, n_starts = 5)
set.seed(1)
idx <- replicate(200, sample(nrow(G), replace = TRUE), simplify = FALSE)
bt  <- boot_lucid(G = G, Z = Z, Y = Y, CoG = Cov, CoY = Cov, model = fit,
                  boot_indices = idx, boot_init = "reference",
                  boot_n_starts = 4,
                  parallel = "snow", ncpus = 4)  # or "multicore" on macOS/Linux
bt$stability$units        # cluster stability per stage x layer
boot_lucid_table(bt, fit) # estimates, CIs, sign agreement
```

See `NEWS.md` for the full list, including the changes in default
behaviour.

## Usage

Please refer to Section 3 of the [R Journal
article](https://journal.r-project.org/articles/RJ-2024-012/) for a full
workflow illustration with real data.

Below are minimal examples showing the simplest usage of `lucid()` under
**early**, **intermediate**, and **late** integrations.

### Minimal Example: Early Integration

``` r
library(LUCIDus)

set.seed(123)

# Exposure (G): 1 variable
G <- matrix(rnorm(100), ncol = 1)

# Omics data (Z): 5 features
Z <- matrix(rnorm(100 * 5), ncol = 5)

# Outcome (Y): continuous
Y <- rnorm(100)

# Fit LUCID with early integration
fit_early <- lucid(
  G = G,
  Z = Z,
  Y = Y,
  family = "normal",
  K = 2
)

summary(fit_early)
```

### Minimal Example: LUCID in Parallel

``` r
# Exposure
G <- matrix(rnorm(100), ncol = 1)

# Two omics layers (Z1 and Z2)
Z1 <- matrix(rnorm(100 * 4), ncol = 4)
Z2 <- matrix(rnorm(100 * 3), ncol = 3)

Z_list <- list(Z1 = Z1, Z2 = Z2)

# Outcome
Y <- rnorm(100)

fit_parallel <- lucid(
  G = G,
  Z = Z_list,
  Y = Y,
  family = "normal",
  lucid_model = "parallel",
  K = list(2,2)
)

summary(fit_parallel)
```

### Minimal Example: LUCID in Serial

``` r
# Exposure
G <- matrix(rnorm(100), ncol = 1)

# Two omics layers for the serial pathway
Z1 <- matrix(rnorm(100 * 4), ncol = 4)
Z2 <- matrix(rnorm(100 * 3), ncol = 3)

Z_list <- list(Z1 = Z1, Z2 = Z2)

# Outcome
Y <- rnorm(100)

fit_serial <- lucid(
  G = G,
  Z = Z_list,
  Y = Y,
  family = "normal",
  lucid_model = "serial",
  K = list(2,2)
)

summary(fit_serial)
```

## Full Workflow Example: Bundled HELIX Data

The examples above use generic random data to show `lucid()`’s call
signature under each integration strategy. The walkthrough below instead
runs a complete, reproducible example on `simulated_HELIX_data`, the
simulated HELIX-study dataset bundled with the package, fitting a LUCID
**parallel** model – one latent cluster variable per omics layer, fit
jointly – since the omics data here comes as three genuinely distinct
layers (methylome, transcriptome, miRNA).

``` r
library(LUCIDus)

# The bundled HELIX dataset: one exposure (postnatal mercury exposure),
# three omics layers, two covariates, and one outcome (a liver enzyme).
data(simulated_HELIX_data)
d <- simulated_HELIX_data

G <- as.matrix(d$phenotype$hs_hg_m_scaled)
colnames(G) <- "mercury_exposure"

Z <- list(
  methylome     = d$methylome,
  transcriptome = d$transcriptome,
  miRNA         = d$miRNA
)

Co <- data.frame(
  age = d$phenotype$hs_child_age_yrs_None,
  sex = as.numeric(d$phenotype$e3_sex_None == "male")
)

Y <- as.matrix(d$phenotype$ck18_scaled)
colnames(Y) <- "ck18"

fit <- estimate_lucid(
  G = G, Z = Z, Y = Y, CoG = Co, CoY = Co,
  lucid_model = "parallel",
  family = "normal",
  K = c(2, 2, 2),
  seed = 2026
)
#> Fitting LUCID parallel model (3 layers)...
#> Finished LUCID parallel model.

class(fit)
#> [1] "lucid_parallel"
```

`lucid_model = "parallel"` selects the architecture; `K = c(2, 2, 2)`
asks for 2 clusters in each of the three layers (in `Z`’s order).
`CoG`/`CoY` are covariates adjusted for in the exposure-to-cluster and
cluster-to-outcome models respectively – here, the same age/sex
covariates for both.

### Reading the fitted model

``` r
summary(fit)
#> 
#> ====================================================
#> LUCID Parallel: Model Summary
#> ====================================================
#> 
#> Model specification
#>   Family                 : gaussian
#>   Number of observations : 420
#>   Clusters per layer     : 2, 2, 2
#> 
#> Missing-data profile by layer
#>   Layer 1 listwise rows : 0 / 420 (0.0%)
#>   Layer 1 sporadic rows : 0 / 420 (0.0%)
#>   Layer 1 missing cells : 0 / 4200 (0.0%)
#>   Layer 2 listwise rows : 0 / 420 (0.0%)
#>   Layer 2 sporadic rows : 0 / 420 (0.0%)
#>   Layer 2 missing cells : 0 / 4200 (0.0%)
#>   Layer 3 listwise rows : 0 / 420 (0.0%)
#>   Layer 3 sporadic rows : 0 / 420 (0.0%)
#>   Layer 3 missing cells : 0 / 4200 (0.0%)
#> 
#> Feature selection overview
#>   G features selected    : 1 / 1 (100.0%)
#>   G features by layer
#>     Layer 1              : 1 / 1 (100.0%)
#>     Layer 2              : 1 / 1 (100.0%)
#>     Layer 3              : 1 / 1 (100.0%)
#>   Z features
#>     Layer 1 selected     : 10 / 10 (100.0%)
#>     Layer 1 multi-cluster: 10
#>     Layer 2 selected     : 10 / 10 (100.0%)
#>     Layer 2 multi-cluster: 10
#>     Layer 3 selected     : 10 / 10 (100.0%)
#>     Layer 3 multi-cluster: 10
#> 
#> Model fit statistics
#>   Log-likelihood         : -16418.39
#>   BIC                    : 35307.24
#>     basis: Eq 13, unstructured covariance count; not comparable across lucid_model
#>   Number of parameters   : 409
#> 
#> Regularization
#>   Rho_G                  : 0.000
#>   Rho_Z_Mu               : 0.000
#>   Rho_Z_Cov              : 0.000
#> 
#> Detailed parameter estimates
#> (1) Y (continuous outcome): intercept, effects of each non-reference latent cluster for each layer of Y (and effect of covariates if included) 
#>                    Gamma
#> (Intercept) -0.921581367
#> Layer1_LC2   0.887412790
#> Layer2_LC2   0.451635404
#> Layer3_LC2   0.145215632
#> age          0.020479804
#> sex         -0.004438508
#>     Residual SD            : 0.8733
#> 
#> (2) Z: mean of omics data for each latent cluster of each layer 
#> Layer 1
#> 
#>               mu_cluster1 mu_cluster2
#> cg_GRHL3        0.2600272  -0.3348435
#> cg_BTF3L4       0.2074475  -0.2679975
#> cg_AL358472.7   0.2269111  -0.3233298
#> cg_HDGF         0.2159952  -0.2557432
#> cg_TDRD5        0.2006832  -0.1923765
#> cg_CSRNP3       0.1867996  -0.1670480
#> cg_HSPD1        0.3116114  -0.3137533
#> cg_EPM2AIP1    -0.1559072   0.2703346
#> cg_AC025171.1   0.2982689  -0.2487247
#> cg_VTRNA1_3    -0.2492034   0.1799058
#> 
#> Layer 2
#> 
#>                   mu_cluster1 mu_cluster2
#> tc_TC01006069_nc -0.247710828   0.4024060
#> tc_SLC9A4         0.196575694  -0.3360925
#> tc_RAB6C_AS1     -0.285416557   0.4202819
#> tc_LOC100129029  -0.002019591   0.1464135
#> tc_BRE            0.113322018  -0.1798971
#> tc_TC03001220_nc -0.259948760   0.3652179
#> tc_TC04002114_nc -0.103523349   0.1719346
#> tc_TC04002369_nc -0.080037398   0.3734979
#> tc_BEND4         -0.224420105   0.2754152
#> tc_SLC9A3         0.316599585  -0.3311861
#> 
#> Layer 3
#> 
#>               mu_cluster1 mu_cluster2
#> miR.101.3p    -1.00724017  0.33154407
#> miR.125a.5p   -0.47491904  0.13614235
#> miR.125b.1.3p  0.08458535  0.02876545
#> miR.127.3p    -0.35954698  0.21458718
#> miR.140.5p    -0.44108658  0.22507940
#> miR.142.3p    -0.68720751  0.21716691
#> miR.144.5p    -0.69630075  0.20387729
#> miR.19a.3p    -0.69420718  0.22219739
#> miR.19b.3p    -0.65408120  0.23596264
#> miR.21.5p     -0.64500898  0.21832305
#> 
#> (3) E: intercept and odds ratio of being assigned to each latent cluster for each exposure for each layer
#> Layer 1
#> 
#>                                 beta         OR
#> (Intercept).cluster2       2.5689810 13.0525171
#> mercury_exposure.cluster2  0.7650081  2.1490118
#> age.cluster2              -0.3408516  0.7111645
#> sex.cluster2              -0.1476711  0.8627149
#> 
#> Layer 2
#> 
#>                                  beta        OR
#> (Intercept).cluster2       0.62204687 1.8627369
#> mercury_exposure.cluster2  1.07982832 2.9441740
#> age.cluster2              -0.18477025 0.8312952
#> sex.cluster2               0.04014996 1.0409669
#> 
#> Layer 3
#> 
#>                                  beta        OR
#> (Intercept).cluster2       0.88239232 2.4166743
#> mercury_exposure.cluster2 -0.27352842 0.7606907
#> age.cluster2               0.05988251 1.0617118
#> sex.cluster2               0.09030780 1.0945111
```

`summary()` reports, per layer: the model specification, the exposure’s
effect on cluster membership (as a log-odds/odds ratio), and each
cluster’s mean omics profile. Two extractor functions read the same
information programmatically, auto-detecting that `fit` is a parallel
model with no further input:

``` r
# Each subject's hard cluster assignment, one vector per layer.
str(get_cluster_assignment(fit))
#> List of 3
#>  $ : num [1:420] 2 1 2 2 2 1 1 1 2 2 ...
#>  $ : num [1:420] 2 1 1 1 1 1 2 1 1 2 ...
#>  $ : num [1:420] 2 2 2 1 2 2 2 1 2 1 ...

# The 5 omics features that most separate the clusters, one layer's worth.
get_top_omics_features(fit, top_n = 5)[["methylome"]]
#>      cg_HSPD1      cg_GRHL3 cg_AL358472.7 cg_AC025171.1     cg_BTF3L4 
#>     0.4470097     0.4252127     0.3933114     0.3909902     0.3398474
```

### Visualizing the clusters’ omics profiles

`plot_cluster_omic_profile()` shows which omics features distinguish the
clusters, and in which direction – one figure per layer for a parallel
fit:

``` r
plot_cluster_omic_profile(fit, top_n = 8)[["methylome"]]
```

![](man/figures/README-profile-1.png)<!-- -->

## Vignettes

Once installed, every vignette below is available with
`vignette("<name>")`. Rendered copies are also in [`docs/`](docs/) in
this repository, viewable directly in a browser without installing the
package:

- [`lucid_3models_normal_outcome`](https://htmlpreview.github.io/?https://github.com/ContiLab-usc/LUCIDus3/blob/main/docs/lucid_3models_normal_outcome.html)
  – a full early/parallel/serial walkthrough, including feature
  selection and bootstrap inference **for each of the three
  strategies**, for a **continuous** outcome.
- [`lucid_3models_binary_outcome`](https://htmlpreview.github.io/?https://github.com/ContiLab-usc/LUCIDus3/blob/main/docs/lucid_3models_binary_outcome.html)
  – the same walkthrough for a **binary** outcome.
- [`lucidus_full_functionality_guide`](https://htmlpreview.github.io/?https://github.com/ContiLab-usc/LUCIDus3/blob/main/docs/lucidus_full_functionality_guide.html)
  – a breadth-first tour of every exported function.
- [`UPDATE-3.3.0`](docs/UPDATE-3.3.0.md) – a written review of the 3.3.0
  correctness pass: every defect found and how it was fixed, and an
  assessment of missing data, variable selection, bootstrap, `summary()`
  and plotting against the two reference papers – including which parts
  are faithful to published method, which are this package’s own
  extensions for parallel and serial, and where the evidence is thinner.
- `NEWS.md` – what changed in each release (3.3.1 at the top).

## Citation

If you use **LUCIDus**, please cite the following papers:

------------------------------------------------------------------------

### **1. Original LUCID Method**

Peng C., Wang J., Asante I., Louie S., Jin R., Chatzi L., Casey G.,
Thomas D.C., Conti D.V. (2019). **A latent unknown clustering
integrating multi-omics data (LUCID) with phenotypic traits.**
*Bioinformatics*, btz667.
<https://doi.org/10.1093/bioinformatics/btz667>

------------------------------------------------------------------------

### **2. LUCIDus Package (R Journal Article for the Extension to Multi-omics)**

Zhao Y., Jia Q., Goodrich J.A., Conti D.V. (2024). **LUCIDus: An R
Package for Implementing Latent Unknown Clustering by Integrating
Multi-omics Data (LUCID) With Phenotypic Traits.** *R Journal*, 16(2),
2024. <https://journal.r-project.org/articles/RJ-2024-012/>

------------------------------------------------------------------------

### **3. LUCID with Missing-Data Imputation (If the Missing Data Imputation Mechanism is Applied)**

Zhao Y., Jia Q., Goodrich J., Darst B., Conti D.V. (2024). **An
extension of latent unknown clustering integrating multi-omics data
(LUCID) incorporating incomplete omics data.** *Bioinformatics
Advances*, 4(1), vbae123. <https://doi.org/10.1093/bioadv/vbae123>
