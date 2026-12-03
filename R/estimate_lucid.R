#' Assemble the top-level \code{em_control} for a LUCID in serial fit
#'
#' A serial fit runs no EM loop of its own: it is a sequence of sub-model
#' fits, each with its own convergence record. Reporting only the stopping
#' controls here left a user with no top-level way to see that a stage had
#' exhausted \code{max_itr} -- they had to reach into
#' \code{submodel[[i]]$em_control} themselves. The settings are therefore
#' returned alongside diagnostics aggregated over the sub-models, with
#' \code{converged} \code{TRUE} only when every stage converged.
#'
#' @param submodel List of the fitted sub-models, one per stage.
#' @param tol,max_itr,max_tot.itr The stopping controls passed to every stage.
#' @return A list: \code{tol}, \code{max_itr}, \code{max_tot.itr} (the
#'   settings), \code{converged} (all stages converged), \code{n_iter} (total
#'   across stages), \code{submodel_converged}, \code{submodel_n_iter}, and
#'   \code{submodel_loglik_trace} (each stage's own log-likelihood trace, as
#'   a list rather than a single vector, since a serial fit has no EM loop of
#'   its own to trace).
#' @noRd
serial_em_control <- function(submodel, tol, max_itr, max_tot.itr) {
  sub_conv <- vapply(submodel,
                     function(s) isTRUE(s$em_control$converged),
                     logical(1))
  sub_iter <- vapply(submodel,
                     function(s) {
                       it <- s$em_control$n_iter
                       if (is.null(it)) NA_integer_ else as.integer(it)[1]
                     },
                     integer(1))
  # Each stage keeps its own loglik_trace; a serial fit has no EM loop of its
  # own to trace, so this is a list of each stage's trace rather than a
  # single vector the way early/parallel's em_control$loglik_trace is.
  sub_trace <- lapply(submodel, function(s) s$em_control$loglik_trace)
  # Per-stage separation flags of the cluster-assignment model (one per
  # layer for a parallel stage).
  sub_sep <- lapply(submodel, function(s) {
    x <- s$em_control$separation
    if (is.null(x)) NA else x
  })
  nm <- names(submodel)
  if (!is.null(nm)) {
    names(sub_conv) <- nm
    names(sub_iter) <- nm
    names(sub_trace) <- nm
    names(sub_sep) <- nm
  }
  list(tol = tol,
       max_itr = max_itr,
       max_tot.itr = max_tot.itr,
       converged = all(sub_conv),
       n_iter = sum(sub_iter, na.rm = TRUE),
       submodel_converged = sub_conv,
       submodel_n_iter = sub_iter,
       submodel_loglik_trace = sub_trace,
       separation = any(unlist(sub_sep), na.rm = TRUE),
       submodel_separation = sub_sep,
       n_starts = if (length(submodel)) submodel[[1]]$em_control$n_starts else 1L)
}

#' @title Fit LUCID models with one or multiple omics layers
#' @description EM algorithm to estimate LUCID with one or multiple omics layers
#' @param lucid_model Specifying LUCID model, "early" for early integration, "parallel" for lucid in parallel,
#' "serial" for lucid in serial
#' @param G an N by P matrix representing exposures
#' @param Z Omics data, if "early", an N by M matrix; If "parallel", a list, each element i is a matrix with N rows and P_i features;
#' If "serial", a list, each element i is a matrix with N rows and p_i features or a list with two or more matrices with N rows and a certain number of features.
#' Every omics block must hold at least 2 features: LUCID clusters a multivariate omics profile, so a single-feature block has no structure to cluster on and is rejected.
#' @param Y a length N vector
#' @param CoG an N by V matrix representing covariates to be adjusted for G -> X
#' @param CoY an N by K matrix representing covariates to be adjusted for X -> Y
#' @param K Number of latent clusters. If "early", an integer greater or equal to 2; If "parallel", an integer vector, same length as Z, with each element being an integer greater or equal to 2 (a list of single integers, \code{list(2, 2)}, as \code{lucid()} takes it, is also accepted);
#' If "serial", a list, each element is either an integer like that for "early" or an list of integers like that for "parallel", same length as Z
#' @param init_omic.data.model The \code{mclust} geometric model used to
#' initialize the omics covariances. One of:
#' \itemize{
#'   \item \code{"auto"} (the default) -- choose by BIC, per omics layer,
#'     among the geometries that layer's sample size and dimension can
#'     identify. This is both more robust and cheaper than \code{NULL}: the
#'     geometries it skips are unidentifiable at that dimension and are also
#'     the most expensive to fit.
#'   \item a single model name, e.g. \code{"VVV"} or \code{"EEV"}, applied to
#'     every layer. \code{"EEV"} was the default before automatic selection
#'     was introduced, and still reproduces that behaviour exactly.
#'   \item a vector of model names. For "parallel" and "serial" this is one
#'     geometry per layer, recycled to the number of layers; for "early" it is
#'     a candidate set that \code{mclust} selects among by BIC.
#'   \item \code{NULL} -- select by BIC among all \code{mclust} models,
#'     unfiltered. Retained for backward compatibility; \code{"auto"} returns
#'     the same geometry far faster.
#' }
#' The fitted object always reports the concrete geometry actually used, never
#' \code{"auto"}. See \code{?mclust::mclustModelNames} for the model names.
#' @param useY logical, if TRUE, EM algorithm fits a supervised LUCID; otherwise
#' unsupervised LUCID.
#' @param tol stopping criterion for the EM algorithm
#' @param max_itr Maximum iterations of the EM algorithm. If the EM algorithm iterates
#' more than max_itr without converging, the EM algorithm is forced to stop.
#' @param max_tot.itr Max number of total iterations for \code{estimate_lucid} function.
#' \code{estimate_lucid} may conduct EM algorithm for multiple times if the algorithm
#' fails to converge.
#' @param Rho_G A scalar. This parameter is the LASSO penalty to regularize
#' exposure coefficients in the G-to-X model. \code{CoG} adjustment covariates
#' are included unpenalized. If user wants to tune the penalty, use the wrapper
#' function \code{lucid}. Penalty tuning is supported for all three
#' integration strategies, "serial" included.
#' @param Rho_Z_Mu A scalar. This parameter is the LASSO penalty to
#' regularize cluster-specific means for omics data (Z). If user wants to tune the
#' penalty, use the wrapper function \code{lucid}. Penalty tuning is supported
#' for all three integration strategies, "serial" included.
#' @param Rho_Z_Cov A scalar. This parameter is the graphical LASSO
#' penalty to estimate sparse cluster-specific variance-covariance matrices for omics
#' data (Z). If user wants to tune the penalty, use the wrapper function \code{lucid}.
#' Penalty tuning is supported for "early" and "parallel". For "serial", only
#' scalar penalty inputs are supported.
#' @param family The distribution of the outcome. For \code{"binary"}, if a
#' cluster's outcome coefficient ends up extreme (\code{|log-odds| > 10}) --
#' the signature of (quasi-)complete separation between cluster membership
#' and Y, an expected risk at small \code{N} since finding clusters that
#' associate with Y is the whole point of LUCID -- a warning names the
#' affected coefficient; see \code{outcome_penalty} for how to avoid it.
#' @param seed Random seed to initialize the EM algorithm
#' @param init_impute Method to initialize the imputation of missing values in
#' LUCID. \code{lod} (the default) initializes the imputation via replacing
#' missing values by LOD / sqrt(2), where LOD is determined by the minimum of
#' each variable in omics data; \code{mix} uses \code{mclust::imputeData} to
#' implement EM Algorithm for Unrestricted General Location Model via the
#' \code{mix} package to impute the missing values in omics data. \code{mix}
#' is archived on CRAN and must be installed manually (e.g. from the CRAN
#' Archive) to use this option; a request for \code{init_impute = "mix"}
#' without \code{mix} installed raises an informative error.
#' @param init_par For "early", an interface to initialize EM algorithm, if mclust,
#' initiate the parameters using the \code{mclust} package, if random, initiate the parameters
#' by drawing from a uniform distribution;
#' For "parallel", mclust is the default for quick convergence;
#' For "serial", each sub-model follows the above depending on it is a "early" or "parallel"
#' @param verbose Logging level for fitting progress. If \code{FALSE}, concise
#' start/finish status lines are printed. If \code{TRUE}, detailed iteration-level
#' traces (including log-likelihood updates) are printed.
#' @param n_starts Number of independent random starts for the EM algorithm
#' (default 1). The EM algorithm converges only to a local optimum, so with
#' \code{n_starts > 1} the model is fitted from that many starting points and the
#' fit with the highest observed-data log-likelihood is returned. Per-start
#' log-likelihoods are recorded in \code{em_control$start_loglik}, which is worth
#' inspecting: a wide spread indicates the likelihood surface is multi-modal and
#' that a single start would have been unreliable.
#' @param outcome_penalty For \code{family = "binary"} only: \code{"none"}
#' (default) fits the outcome model with plain \code{glm(family = binomial())}.
#' \code{"firth"} uses Firth's penalized-likelihood logistic regression (via
#' the \pkg{logistf} package) instead. At small \code{N}, cluster membership
#' can end up (quasi-)perfectly separating a binary Y -- LUCID's whole
#' purpose is finding clusters that associate with Y, so this is an expected
#' risk, not a sign anything is wrong with the fit -- and under separation
#' plain logistic regression's MLE, while finite, is numerically extreme
#' (very large odds ratios with very wide confidence intervals that are not
#' reliable point/interval estimates). \code{estimate_lucid()} warns when
#' this happens (a cluster's outcome coefficient exceeds |log-odds| = 10);
#' \code{outcome_penalty = "firth"} avoids it by construction, at the cost of
#' a small bias toward the null on every outcome coefficient (Firth's
#' penalty is a global bias-variance tradeoff, not something applied only
#' when separation occurs). Ignored (and an error if explicitly requested)
#' for \code{family = "normal"}, which has no equivalent separation to
#' correct for.
#' @param Beta_ridge A non-negative scalar (default 0). Ridge (weight-decay)
#' penalty on the multinomial cluster-assignment coefficients (G -> X, and,
#' for "serial", the stage-to-stage transition coefficients), passed to
#' \code{nnet::multinom(decay = )}. Unlike \code{Rho_G} it does no selection,
#' so it is applied at every serial stage. A small value (e.g. 0.01-0.1)
#' keeps the coefficients finite when a cluster is (nearly) perfectly
#' predicted -- separation, which otherwise produces huge, unstable estimates
#' and bootstrap intervals. Fits flag suspected separation in
#' \code{em_control$separation} and with a warning. Not used together with
#' \code{Rho_G > 0}, whose LASSO already regularizes these coefficients.
#' @param outcome_method How the cluster-to-outcome (X -> Y) model is
#' estimated. "auto" (default) uses "weighted" when \code{useY = TRUE} (the
#' outcome model is part of the EM) and "pip" when \code{useY = FALSE}: a
#' regression of Y on each subject's non-reference posterior cluster
#' probabilities (plus \code{CoY}), which is not attenuated towards zero by
#' cluster misclassification (the estimator of LUCIDus 3.1.0). "weighted" with
#' \code{useY = FALSE} reproduces LUCIDus 3.2.0-3.3.0.
#' @param init_model Optional fitted model of the same \code{lucid_model}, K
#' and data dimensions to initialize the EM from (warm start), e.g. the point
#' estimate when refitting a bootstrap resample. For "serial", each stage is
#' initialized from the corresponding \code{init_model$submodel[[i]]}. A
#' mismatched model is ignored with a warning.
#'
#' @section Cluster labels:
#' Cluster labels are arbitrary in a mixture model, so LUCIDus fixes them by a
#' deterministic rule. When the outcome is used to estimate the clusters
#' (\code{useY = TRUE}), clusters are ordered by increasing outcome level (for
#' "serial", at the final stage). Every model or stage estimated without the
#' outcome (\code{useY = FALSE}, and every non-final "serial" stage) is
#' ordered by expected cluster size: cluster 1 (the reference) is the largest
#' cluster, with near-ties broken by the omics cluster means. With
#' \code{useY = FALSE} the labels therefore do not depend on which outcome is
#' attached.
#'
#' @section Covariates in "serial":
#' \code{CoG} adjusts the first stage's exposure-to-cluster model only and
#' \code{CoY} the outcome model of the final stage only; later stages are
#' regressed on the previous stage's posterior probabilities alone.
#'
#' @import mclust
#' @import stats
#' @import utils
#' @import glasso
#' @import glmnet
#' @return An object of class \code{early_lucid}, \code{lucid_parallel} or
#' \code{lucid_serial} according to \code{lucid_model}. All three are lists;
#' the components common to every fit are:
#'
#' \describe{
#'   \item{res_Beta}{Estimates of the exposure-to-cluster (G -> X) association.
#'     For "early", a \code{K} by \code{(1 + P + V)} matrix of multinomial
#'     logistic coefficients, cluster 1 as reference. For "parallel" and
#'     "serial", a list holding the fitted object and the coefficient matrix
#'     per layer or stage.}
#'   \item{res_Mu}{Cluster-specific omics means (the mu of X -> Z). A
#'     \code{K} by \code{M} matrix for "early"; a list by layer or stage
#'     otherwise.}
#'   \item{res_Sigma}{Cluster-specific omics variance-covariance matrices (the
#'     sigma of X -> Z). A list of \code{K} matrices for "early"; a list by
#'     layer or stage otherwise.}
#'   \item{res_Gamma}{Estimates of the cluster-to-outcome (X -> Y) association,
#'     holding \code{beta} (absolute cluster levels), the reference-coded
#'     \code{cluster_effect} contrasts printed by \code{summary()}, any
#'     \code{covariate} coefficients, the residual \code{sigma} for a normal
#'     outcome, and the \code{parameterization} used.}
#'   \item{inclusion.p}{Posterior probability of cluster membership for each
#'     observation, \eqn{r_{ij}} of Eq 3. An \code{N} by \code{K} matrix for
#'     "early"; a list by layer or stage otherwise.}
#'   \item{K}{Number of latent clusters: an integer for "early", a list of
#'     integers for "parallel" and "serial".}
#'   \item{var.names}{Names of the G, Z and Y variables, as
#'     \code{list(Gnames, Znames, Ynames)}.}
#'   \item{init_omic.data.model}{The \code{mclust} geometric model actually used
#'     for the omics covariances -- a concrete model name, never \code{"auto"},
#'     with one entry per omics layer for "parallel" and per stage for "serial".
#'     Under automatic selection this is the geometry BIC chose, which is what
#'     \code{summary()} counts parameters from and what \code{boot_lucid()}
#'     refits, so every bootstrap replicate uses the same geometry as the point
#'     estimates.}
#'   \item{family}{Outcome distribution, "normal" or "binary".}
#'   \item{useY}{Whether the outcome was used in fitting, i.e. whether the model
#'     is supervised.}
#'   \item{Z}{The omics data the model was fitted to, for every integration
#'     strategy: sporadically missing cells hold their imputed values and
#'     listwise-missing rows remain \code{NA}. For "serial" it is a list with
#'     one element per stage, each that stage's fitted omics (identical to
#'     \code{submodel[[i]]$Z}). Before 3.3.0 a serial fit stored the omics
#'     \emph{as supplied} here instead, with every missing value intact.}
#'   \item{init_impute}{The imputation method used to initialize missing omics
#'     values.}
#'   \item{init_par}{The parameter-initialization method used.}
#'   \item{Rho}{The penalties actually applied, as
#'     \code{list(Rho_G, Rho_Z_Mu, Rho_Z_Cov)}. On a \code{\link{lucid}}
#'     fit this reports the penalties that were \emph{tuned}; the companion
#'     \code{Rho_fit} there records what the returned estimates were produced
#'     under (zero, after the selection refit). \code{\link{boot_lucid}}
#'     reads \code{Rho_fit}.}
#'   \item{outcome_penalty}{The \code{outcome_penalty} the model was fit
#'     with (\code{"none"} or \code{"firth"}); \code{boot_lucid()} reads
#'     this back to refit every bootstrap replicate the same way.}
#'   \item{missing_summary}{How much omics data was missing and in what pattern,
#'   using the taxonomy of the incomplete-omics extension: \code{complete_rows},
#'   \code{listwise_rows} (a whole omics layer missing for that subject) and
#'   \code{sporadic_rows} (some features missing), the corresponding
#'   proportions, and cell-level counts \code{total_missing_cells},
#'   \code{sporadic_missing_cells} and \code{prop_total_missing_cells}.
#'
#'   For "parallel", a \code{layer_summary} data frame plus
#'   \code{cross_layer}: the pooled proportion of missing \emph{cells} (not
#'   the mean of per-layer rates, which would weight a one-feature layer like
#'   a fifty-feature one), \code{rows_missing_any_layer},
#'   \code{rows_missing_all_layers} and \code{missing_pattern_counts}, the
#'   joint across-layer pattern. The joint view is what distinguishes a
#'   subject missing one whole layer -- who still contributes to every other
#'   layer's E-step -- from one missing all of them.
#'
#'   For "serial", \code{n_stages}, a per-stage breakdown, and
#'   \code{carried_forward}, which holds \code{by_stage} (subjects with no
#'   observed omics value at all, per stage) and \code{into_next_stage} (the
#'   same counts per transition). See the Missing data section below for why
#'   that matters.
#'
#'   When anything was imputed, \code{imputation_quality} holds the
#'   \code{\link{check_imputation_quality}} score for the fit's own
#'   imputation (per layer for "parallel"); a fit whose imputed values sit far
#'   from the observed ones warns rather than passing silently.}
#'   \item{em_control}{The stopping controls used (\code{tol}, \code{max_itr},
#'     \code{max_tot.itr}), which bootstrap refits reuse, together with
#'     convergence diagnostics. For "early" and "parallel" these are
#'     \code{converged} (\code{FALSE}, with a warning, if the fit exhausted
#'     \code{max_itr} without meeting \code{tol}), \code{n_iter},
#'     \code{n_restart}, \code{loglik_trace}, \code{n_starts} and
#'     \code{n_starts_ok}. A "serial" fit runs no EM loop of its own, so it
#'     reports \code{converged} (\code{TRUE} only if every sub-model converged),
#'     \code{n_iter} (the total across sub-models), the per-sub-model
#'     \code{submodel_converged} and \code{submodel_n_iter}, and
#'     \code{submodel_loglik_trace} (each sub-model's own \code{loglik_trace},
#'     by stage); the full diagnostics for a stage are in
#'     \code{submodel[[i]]$em_control}. For all three model types, the
#'     log-likelihood trace is checked for monotonicity as it is recorded: a
#'     decrease beyond a small, majorization-step-aware slack triggers a
#'     \code{warning()} naming the iteration (or stage) and the two values,
#'     once per fit with a total rather than once per iteration. What such a
#'     decrease means depends on the regime, and the message says so: under a
#'     plain EM step the objective cannot decrease, so a drop is a genuine
#'     numerical problem; under sporadic missingness or a penalty the
#'     imputation step is a majorization and the penalized mean/covariance
#'     updates are approximate maximizers, so a bounded decrease is expected
#'     behaviour of the algorithm as specified.}
#' }
#'
#' The remaining components appear only for some model types:
#'
#' \describe{
#'   \item{likelihood}{The observed-data log-likelihood at the returned
#'     estimates, present for all three model types. For "early" and
#'     "parallel" this is the single joint log-likelihood from the EM fit. A
#'     "serial" fit runs no joint EM loop -- it is a sequence of conditionally
#'     fitted stages -- so its \code{likelihood} is instead the \emph{sum} of
#'     each stage's own log-likelihood (matching \code{cal_loglik_serial()});
#'     the individual per-stage values are in \code{submodel[[i]]$likelihood}.}
#'   \item{select}{Feature-selection indicators, present for all three model
#'     types. \code{select$selectG} and \code{select$selectZ} are logical
#'     vectors of retained exposures and omics features. For "parallel",
#'     \code{select$selectG} is the exposure-wise union across layers (selected
#'     in at least one layer), \code{select$selectG_layer} holds the per-layer
#'     exposure selection, and \code{select$selectZ} holds the per-layer omics
#'     selection (a list with at least one layer's selection reported). For
#'     "serial", \code{select} is \strong{stage 1's own selection only}
#'     (\code{submodel[[1]]$select}) -- stage 1 is the only stage whose G is
#'     the user's actual exposures; every later stage's G is the previous
#'     stage's posterior cluster-membership probabilities, so \code{Rho_G} is
#'     always 0 there and that stage's \code{selectG} is not a meaningful
#'     exposure-selection result (its \code{selectZ} still is). The complete
#'     per-stage selection record remains available at
#'     \code{submodel[[i]]$select} for every \code{i}.}
#'   \item{N}{Number of observations. Present for "parallel" and "serial"; for
#'     "early", use \code{nrow(fit$inclusion.p)}.}
#'   \item{z}{The E-step responsibilities over the joint cluster configuration
#'     across layers, before they are marginalised into \code{inclusion.p}.
#'     Present for "parallel" only -- nothing in the package reads this field,
#'     and there is no plan to extend it to "serial".}
#'   \item{res_Delta}{Estimates of the between-stage cluster transition
#'     associations, one element per transition (length \code{n_stages - 1}).
#'     Element \code{i} is the coefficient object of stage \code{i + 1} fitted
#'     with stage \code{i}'s cluster assignment in place of the exposures, so it
#'     has the same structure as \code{res_Beta} for that stage. Present for
#'     "serial" only.}
#'   \item{submodel}{The fitted sub-models, one per stage, each itself an
#'     \code{early_lucid} or \code{lucid_parallel} object. Present for "serial"
#'     only.}
#' }
#'
#' @section Missing data:
#' Missing values are allowed in \code{Z} only (a missing value in \code{G},
#' \code{Y}, \code{CoG} or \code{CoY} is rejected), and are handled for all
#' three integration strategies, for both outcome families. Two patterns are
#' modelled, following the incomplete-omics extension: \emph{listwise}, where
#' a subject has no omics measurement at all, whose likelihood contribution
#' drops the omics term so its cluster posterior is driven by the exposures
#' (and the outcome, if supervised); and \emph{sporadic}, where individual
#' cells are missing, which are treated as parameters and re-imputed inside
#' the EM loop from the current cluster model. Both may occur together. For a
#' "parallel" fit each layer is handled on its own, so a subject missing one
#' whole layer still contributes fully to every other layer.
#'
#' A feature with \strong{no} observed value in any row is rejected: no
#' cluster mean or covariance can be estimated for it.
#'
#' Two consequences of the sporadic (integrated-imputation) approach are worth
#' stating plainly, because they affect how the reported numbers may be used:
#' \itemize{
#'   \item \code{likelihood} is the \strong{integrated-imputation
#'     objective}, not the observed-data likelihood: once a cell is imputed the
#'     density is evaluated at full dimension, treating the imputed value as
#'     data. It is therefore not comparable across datasets with different
#'     amounts of missingness, and the BIC inherits that -- the imputed cells
#'     are not counted as parameters and \code{N} is charged in full.
#'   \item \code{\link{predict_lucid}} instead \emph{marginalizes} over
#'     missing coordinates, evaluating the density on the observed ones only.
#'     So the same subject's cluster posterior can differ slightly between fit
#'     time and predict time. Neither is wrong; they are different, and
#'     deliberately so.
#' }
#'
#' For a "serial" model, missingness is handled within each stage and is
#' \strong{not} propagated across stages: a subject with no omics at stage 1
#' is carried into stage 2 as a fully-weighted pseudo-exposure, because that
#' stage's "G" is the previous stage's posterior cluster probabilities. This is
#' a property of the serial specification (each stage is its own sub-model),
#' not something the fit corrects;
#' \code{missing_summary$carried_forward} reports how many subjects are
#' affected so the limitation is at least visible.
#'
#' @examples
#' i <- 1008
#' set.seed(i)
#' G <- matrix(rnorm(500), nrow = 100)
#' Z1 <- matrix(rnorm(1000), nrow = 100)
#' Z2 <- matrix(rnorm(1000), nrow = 100)
#' Z3 <- matrix(rnorm(1000), nrow = 100)
#' Z <- list(Z1 = Z1, Z2 = Z2, Z3 = Z3)
#' Y <- rnorm(100)
#' CoY <- matrix(rnorm(200), nrow = 100)
#' CoG <- matrix(rnorm(200), nrow = 100)
#' fit1 <- estimate_lucid(G = G, Z = Z, Y = Y, K = list(2, 2, 2),
#' lucid_model = "serial",
#' family = "normal",
#' seed = i,
#' CoG = CoG, CoY = CoY,
#' useY = TRUE,
#' max_itr = 20, max_tot.itr = 50)
#' @export
#'
estimate_lucid <- function(lucid_model = c("early", "parallel","serial"),
                      G, Z, Y, CoG = NULL, CoY = NULL, K,
                      init_omic.data.model = "auto",
                      useY = TRUE,
                      tol = 1e-3,
                      max_itr = 1e3,
                      max_tot.itr = 1e4,
                      Rho_G = 0,
                      Rho_Z_Mu = 0,
                      Rho_Z_Cov = 0,
                      family = c("normal", "binary"),
                      seed = 123,
                      init_impute = c("lod", "mix"),
                      init_par = c("mclust", "random"),
                      verbose = FALSE,
                      n_starts = 1L,
                      outcome_penalty = c("none", "firth"),
                      Beta_ridge = 0,
                      outcome_method = c("auto", "pip", "weighted"),
                      init_model = NULL) {
  family <- normalize_family_label(family)
  outcome_penalty <- match.arg(outcome_penalty)
  outcome_method <- resolve_outcome_method(outcome_method, useY)
  Beta_ridge <- check_beta_ridge(Beta_ridge)
  if (identical(outcome_penalty, "firth") && !is_binary_family(family)) {
    stop("outcome_penalty = 'firth' (Firth's penalized logistic regression) ",
         "only applies to a binary outcome; family = 'normal' has no ",
         "separation to correct for. Use outcome_penalty = 'none'.",
         call. = FALSE)
  }
  # Resolve here rather than leaving it to est_lucid(). The serial path assembles
  # its own result list and stored whatever was passed, so a caller who took the
  # default got the unevaluated c("mix", "lod") / c("mclust", "random") back on
  # the fit -- a record of the choice that was never made, and one that a
  # bootstrap refit reading these fields would carry forward.
  init_impute <- match.arg(init_impute)
  init_par <- match.arg(init_par)
  # Resolve lucid_model here too, for the same reason: a caller who omitted it
  # (relying on the documented "early" default) previously had the unevaluated
  # 3-element default vector forwarded to est_lucid() as-is, which has its own,
  # different default and no way to tell "not supplied" from "supplied the
  # wrong length" -- match.arg() inside est_lucid() then rejected it outright,
  # so estimate_lucid() could not actually be called without naming
  # lucid_model explicitly, despite its signature advertising a default.
  lucid_model <- match.arg(lucid_model)
  # Reject an unusable geometry here, where the message can name the valid
  # set, rather than letting it surface from inside mclust as the opaque
  # "mclust failed for specified model".
  validate_geometry_arg(init_omic.data.model)
  # lucid() and tune_lucid() take a parallel model's K as a list, one element
  # per layer (K = list(2, 2)); accept the same form here instead of failing
  # inside check_K() with "invalid 'type' (list) of argument".
  if (lucid_model == "parallel" && is.list(K) &&
      all(vapply(K, function(k) is.numeric(k) && length(k) == 1L, logical(1)))) {
    K <- unlist(K)
  }
  if (lucid_model == "early" || lucid_model == "parallel"){
    # ========================== Early Integration ==========================
    # ========================== LUCID IN PARALLEL ==========================
    results <- est_lucid(lucid_model = lucid_model,
                         G = G,
                         Z = Z,
                         Y = Y,
                         CoG = CoG,
                         CoY = CoY, K = K,
                         init_omic.data.model = init_omic.data.model,
                         useY = useY,
                         tol = tol,
                         max_itr = max_itr,
                         max_tot.itr = max_tot.itr,
                         Rho_G = Rho_G,
                         Rho_Z_Mu = Rho_Z_Mu,
                         Rho_Z_Cov = Rho_Z_Cov,
                         family = family,
                         seed = seed,
                         init_impute = init_impute,
                         init_par = init_par,
                         verbose = verbose,
                         n_starts = n_starts,
                         outcome_penalty = outcome_penalty,
                         Beta_ridge = Beta_ridge,
                         outcome_method = outcome_method,
                         init_model = init_model)
    return(results)
  }else{
    # ========================== LUCID IN Serial ==========================
    if (!is.list(K)) {
      if (is.numeric(K) && length(K) > 0) {
        # Backward-compatible support: serial with only early stages may pass K as numeric vector.
        K <- as.list(as.numeric(K))
      } else {
        stop("For LUCID in Serial, K should be a non-empty list!")
      }
    }
    if (length(K) == 0) {
      stop("For LUCID in Serial, K should be a non-empty list!")
    }
    if (is.null(Z)) {
      stop("Input data 'Z' is missing")
    }
    if (!is.list(Z)) {
      stop("Input data 'Z' should be a list for LUCID in Serial!")
    }
    if (length(Z) != length(K)) {
      stop("Z and K should be two lists of the same length for LUCID in Serial!")
    }

    # Validate G/Y/CoG/CoY completeness here, at the top level, rather than
    # letting a missing value surface only once stage 1's nested est_lucid()
    # re-runs this same check -- otherwise the error reports as coming from
    # inside a sub-fit instead of from the call the user actually made.
    check_complete_input(G, "G")
    check_complete_input(Y, "Y")
    check_complete_input(CoG, "CoG")
    check_complete_input(CoY, "CoY")
    check_omics_estimable(Z, "Z")

    normalize_serial_block <- function(z_block, k_block, block_id = "root") {
      if (is.list(k_block)) {
        if (!is.list(z_block)) {
          stop(paste0("For LUCID in Serial, input data 'Z' must match 'K' structure. Nested K at ",
                      block_id, " requires nested Z list."))
        }
        if (length(z_block) != length(k_block)) {
          stop(paste0("For LUCID in Serial, nested Z length must equal nested K length at ",
                      block_id, "."))
        }
        out <- vector("list", length(z_block))
        for (j in seq_along(z_block)) {
          out[[j]] <- normalize_serial_block(z_block[[j]], k_block[[j]],
                                             block_id = paste0(block_id, ".", j))
        }
        names(out) <- names(z_block)
        return(out)
      }

      if (!is.numeric(k_block) || length(k_block) != 1 || is.na(k_block) || k_block < 2) {
        stop(paste0("For estimate_lucid(..., lucid_model = 'serial'), each non-list K entry ",
                    "must be a single integer >= 2. Invalid entry at ", block_id, "."))
      }

      z_mat <- as.matrix(z_block)
      if (!is.numeric(z_mat)) {
        stop(paste0("For LUCID in Serial, Z block at ", block_id, " must be numeric."))
      }
      z_mat
    }

    for (i in seq_along(K)) {
      Z[[i]] <- normalize_serial_block(Z[[i]], K[[i]], block_id = paste0("stage", i))
    }

    extract_nonref_pip <- function(model_obj, n_obs) {
      if (inherits(model_obj, "early_lucid")) {
        p <- as.matrix(model_obj$inclusion.p)
        if (ncol(p) <= 1) {
          return(matrix(numeric(0), nrow = n_obs))
        }
        return(p[, -1, drop = FALSE])
      }
      if (inherits(model_obj, "lucid_parallel")) {
        p_list <- model_obj$inclusion.p
        p_nonref <- lapply(p_list, function(p) {
          p <- as.matrix(p)
          if (ncol(p) <= 1) {
            matrix(numeric(0), nrow = nrow(p))
          } else {
            p[, -1, drop = FALSE]
          }
        })
        if (length(p_nonref) == 0) {
          return(matrix(numeric(0), nrow = n_obs))
        }
        return(do.call(cbind, p_nonref))
      }
      stop("Unsupported submodel class in serial pipeline.")
    }

    fit_serial_stage <- function(stage_idx,
                                 stage_model,
                                 G_stage,
                                 Z_stage,
                                 Y_stage,
                                 CoG_stage,
                                 CoY_stage,
                                 K_stage,
                                 useY_stage,
                                 family_stage) {
      G_stage <- as.matrix(G_stage)
      if (!is.numeric(G_stage)) {
        stop("Serial stage input G must be numeric.")
      }

      # Stage 1's G is the user's real exposures; every later stage's G is the
      # *previous* stage's posterior cluster-membership probabilities
      # (stage_G <- post.p below), not an exposure. Penalizing/selecting on
      # that pseudo-G has no interpretation as exposure selection, so Rho_G is
      # forced to 0 there unconditionally -- not only when it happens to have
      # fewer than 2 columns.
      rho_g_stage <- Rho_G
      if (rho_g_stage > 0 && stage_idx > 1) {
        rho_g_stage <- 0
        if (verbose) {
          cat(sprintf("Stage %d: Rho_G forced to 0 -- this stage's G is the previous stage's cluster assignment, not an exposure.\n",
                      stage_idx))
        }
      }

      # Warm start: each stage from the matching stage of init_model (if any).
      stage_init <- NULL
      if (!is.null(init_model) && inherits(init_model, "lucid_serial") &&
          length(init_model$submodel) >= stage_idx) {
        stage_init <- init_model$submodel[[stage_idx]]
      }
      stage_args <- list(
        lucid_model = stage_model,
        G = G_stage,
        Z = Z_stage,
        Y = Y_stage,
        CoG = CoG_stage,
        CoY = CoY_stage,
        K = K_stage,
        init_omic.data.model = init_omic.data.model,
        useY = useY_stage,
        tol = tol,
        max_itr = max_itr,
        max_tot.itr = max_tot.itr,
        Rho_G = rho_g_stage,
        Rho_Z_Mu = Rho_Z_Mu,
        Rho_Z_Cov = Rho_Z_Cov,
        family = family_stage,
        seed = seed + stage_idx * 1900,
        init_impute = init_impute,
        init_par = init_par,
        verbose = isTRUE(verbose),
        # Only a final stage fitted WITH the outcome is labelled by it; every
        # stage estimated without Y (all upstream stages, and the final stage
        # when useY = FALSE) is labelled by expected cluster size (see
        # size_order_index()), so the labels do not depend on the outcome.
        relabel_by_outcome = (stage_idx == n_stage) && isTRUE(useY_stage),
        n_starts = n_starts,
        # Firth (if requested) applies only to the final stage's real Y.
        outcome_penalty = if (stage_idx == n_stage) outcome_penalty else "none",
        Beta_ridge = Beta_ridge,
        outcome_method = if (stage_idx == n_stage) outcome_method else "auto",
        init_model = stage_init
      )
      if (isTRUE(verbose)) {
        return(do.call(est_lucid, stage_args))
      }

      stage_fit <- NULL
      invisible(capture.output(
        stage_fit <- do.call(est_lucid, stage_args)
      ))
      stage_fit
    }

    n_stage <- length(K)
    post.p.list <- vector(mode = "list", length = n_stage)
    res.mu.list <- vector(mode = "list", length = n_stage)
    res.sigma.list <- vector(mode = "list", length = n_stage)
    res.delta.list <- vector(mode = "list", length = max(0, n_stage - 1))
    Znames <- vector(mode = "list", length = n_stage)
    submodel <- vector(mode = "list", length = n_stage)
    missing_by_stage <- vector(mode = "list", length = n_stage)
    has_penalty <- function(model_obj) {
      if (is.null(model_obj$Rho)) return(FALSE)
      any(unlist(model_obj$Rho[c("Rho_G", "Rho_Z_Mu", "Rho_Z_Cov")]) != 0)
    }
    stage_selection_msg <- function(model_obj) {
      if (inherits(model_obj, "early_lucid")) {
        g_sel <- sum(model_obj$select$selectG)
        g_tot <- length(model_obj$select$selectG)
        z_sel <- sum(model_obj$select$selectZ)
        z_tot <- length(model_obj$select$selectZ)
        return(sprintf("Selected G: %d/%d; Selected Z: %d/%d.", g_sel, g_tot, z_sel, z_tot))
      }
      if (inherits(model_obj, "lucid_parallel")) {
        g_sel <- sum(model_obj$select$selectG)
        g_tot <- length(model_obj$select$selectG)
        z_sel <- vapply(model_obj$select$selectZ, function(x) {
          if (is.null(dim(x))) sum(x) else sum(colSums(x) > 0)
        }, numeric(1))
        z_tot <- vapply(model_obj$select$selectZ, function(x) {
          if (is.null(dim(x))) length(x) else ncol(x)
        }, numeric(1))
        return(sprintf("Selected G: %d/%d; Selected Z by layer: %s.",
                       g_sel, g_tot, paste0(z_sel, "/", z_tot, collapse = ", ")))
      }
      ""
    }

    if (!isTRUE(verbose)) {
      cat(sprintf("Fitting LUCID serial model (%d stages)...\n", n_stage))
    }

    post.p <- NULL
    for (stage_idx in seq_len(n_stage)) {
      if (verbose) {
        cat(sprintf("Fitting LUCID serial model (Stage %d/%d)...\n", stage_idx, n_stage))
      }

      is_last <- (stage_idx == n_stage)
      stage_model <- if (is.list(K[[stage_idx]])) "parallel" else "early"
      stage_K <- if (is.list(K[[stage_idx]])) {
        as.numeric(unlist(K[[stage_idx]], use.names = FALSE))
      } else {
        as.numeric(K[[stage_idx]])
      }
      stage_Y <- if (is_last) Y else runif(nrow(G))
      stage_family <- if (is_last) family else "normal"
      stage_useY <- if (is_last) useY else FALSE
      stage_CoY <- if (is_last) CoY else NULL
      stage_CoG <- if (stage_idx == 1) CoG else NULL
      stage_G <- if (stage_idx == 1) G else post.p

      temp_model <- fit_serial_stage(
        stage_idx = stage_idx,
        stage_model = stage_model,
        G_stage = stage_G,
        Z_stage = Z[[stage_idx]],
        Y_stage = stage_Y,
        CoG_stage = stage_CoG,
        CoY_stage = stage_CoY,
        K_stage = stage_K,
        useY_stage = stage_useY,
        family_stage = stage_family
      )
      if (!isTRUE(verbose)) {
        if (has_penalty(temp_model)) {
          cat(sprintf("  Stage %d/%d (%s) finished: log-likelihood = %.3f. %s\n",
                      stage_idx, n_stage, stage_model, temp_model$likelihood,
                      stage_selection_msg(temp_model)))
        } else {
          cat(sprintf("  Stage %d/%d (%s) finished: log-likelihood = %.3f.\n",
                      stage_idx, n_stage, stage_model, temp_model$likelihood))
        }
      }

      post.p.list[[stage_idx]] <- temp_model$inclusion.p
      res.mu.list[[stage_idx]] <- temp_model$res_Mu
      res.sigma.list[[stage_idx]] <- temp_model$res_Sigma
      Znames[[stage_idx]] <- temp_model$var.names$Znames
      submodel[[stage_idx]] <- temp_model
      missing_by_stage[[stage_idx]] <- temp_model$missing_summary

      if (stage_idx == 1) {
        res_Beta <- temp_model$res_Beta
        Gnames <- temp_model$var.names$Gnames
      } else {
        res.delta.list[[stage_idx - 1]] <- temp_model$res_Beta
      }

      if (is_last) {
        res_Gamma <- temp_model$res_Gamma
        Ynames <- temp_model$var.names$Ynames
      } else {
        post.p <- extract_nonref_pip(temp_model, n_obs = nrow(G))
        if (ncol(post.p) == 0) {
          stop(paste0("Sub Model ", stage_idx,
                      " produced no non-reference cluster probabilities to pass forward."))
        }
      }
    }

    if(verbose){
      cat("Success: LUCID serial model constructed!", "\n\n")
    } else {
      cat("Finished LUCID serial model.\n")
    }
    serial_missing_summary <- list(
      n_stages = n_stage,
      stage = missing_by_stage,
      # Serial-specific, and the thing a serial model's user most needs to
      # know: from stage 2 on, a stage's "G" is the PREVIOUS stage's posterior
      # cluster probabilities, and a subject whose omics were entirely missing
      # at that previous stage still enters the next stage with full weight --
      # its posterior there was driven only by the stage's own predictors, not
      # by any omics measurement.  Nothing recorded how many subjects were in
      # that position, so the limitation was invisible.  See ?estimate_lucid.
      carried_forward = .serial_carried_forward(Z, n_stage)
    )
    results <- list(res_Beta = res_Beta,
                    res_Mu = res.mu.list,
                    res_Sigma = res.sigma.list,
                    res_Delta = res.delta.list,
                    res_Gamma = res_Gamma,
                    K = K,
                    N = nrow(G),
                    var.names =list(Gnames = Gnames,
                                    Znames = Znames,
                                    Ynames = Ynames),
                    # The geometry each stage actually fitted, not the raw
                    # argument. Storing the argument meant a serial fit never
                    # reported its resolved geometry, so "auto" (or NULL) would
                    # reach boot_lucid(), which reads this field back to refit
                    # -- every bootstrap replicate would have re-selected a
                    # geometry and bootstrapped a different model than the
                    # point estimates. Mirrors early's `model.best` and
                    # parallel's `resolved`.
                    init_omic.data.model = .serial_resolved_geometry(submodel,
                                                                    init_omic.data.model),
                    inclusion.p = post.p.list,
                    family = family,
                    useY = useY,
                    # The omics the model was FITTED to, one element per stage,
                    # same as early and parallel.  This used to be the raw
                    # input with every NA intact, so `fit$Z` meant two
                    # different things depending on the integration strategy
                    # and anyone writing strategy-agnostic code had to know
                    # which.  The raw input is still recoverable from the
                    # caller; the imputed blocks were only on $submodel[[i]]$Z.
                    # names(Z) are the stage labels the caller supplied, and
                    # plot_cluster_omic_profile() titles its panels from them,
                    # so they must survive the switch to the fitted blocks.
                    Z = stats::setNames(lapply(submodel, function(sm) sm$Z),
                                        names(Z)),
                    init_impute = init_impute,
                    init_par = init_par,
                    submodel = submodel,
                    missing_summary = serial_missing_summary,
                    Rho = list(Rho_G = Rho_G,
                               Rho_Z_Mu = Rho_Z_Mu,
                               Rho_Z_Cov = Rho_Z_Cov),
                    outcome_penalty = outcome_penalty,
                    Beta_ridge = Beta_ridge,
                    outcome_method = outcome_method,
                    em_control = serial_em_control(submodel, tol = tol,
                                                   max_itr = max_itr,
                                                   max_tot.itr = max_tot.itr)
    )
    class(results) <- c("lucid_serial")

    # `likelihood`: a serial chain is a sequence of conditional fits, not one
    # joint EM, so there is no single joint log-likelihood to report. We
    # instead surface the sum of each stage's own likelihood, matching
    # cal_loglik_serial() (R/summary.R) exactly -- this makes `likelihood` a
    # field present on all three model types.
    results$likelihood <- cal_loglik_serial(results)

    # `select`: only stage 1's G is the user's real exposures -- every later
    # stage's G is the previous stage's cluster-membership probabilities
    # (Rho_G is forced to 0 there; see fit_serial_stage() above), so only
    # stage 1's selectG means "which exposures were selected." This mirrors
    # how res_Beta above is already stage-1-scoped. The complete per-stage
    # record (including each stage's selectZ, which is meaningful throughout)
    # remains at submodel[[i]]$select for every i, as consumed today by
    # has_unselected_feature_serial() (R/boot_lucid.R).
    results$select <- submodel[[1]]$select

    # No serial `z`: `z` (the joint E-step responsibility array, present on
    # parallel fits only) has no downstream reader anywhere in the package,
    # and the only code that ever read it -- reorder_lucid()/reorder_z(),
    # themselves already dead and removed -- is gone. There is nothing this
    # field would serve even if resurrected.

    return(results)
  }
}


# =============================================================================
# est_lucid(): the EM workhorse for "early" and "parallel" (merged in from the
# former em.R). estimate_lucid() above dispatches to this for early/parallel and
# drives its own stage loop for serial; lucid.R and boot_lucid.R also call this
# directly (bypassing estimate_lucid()), so it is not exclusively the wrapper
# above's private engine, just its closest and most frequent caller.
# =============================================================================

#' EM workhorse for the "early" and "parallel" LUCID models
#'
#' Runs the EM algorithm to convergence for a single early- or
#' parallel-integration fit. This is the actual estimation engine:
#' \code{estimate_lucid()} dispatches to it directly for early/parallel and
#' calls it once per stage for serial; \code{lucid()} and \code{boot_lucid()}
#' also call it directly, bypassing \code{estimate_lucid()} entirely.
#'
#' \code{n_starts > 1} runs \code{n_starts} independent EM initializations
#' (via a recursive self-call with \code{n_starts = 1}) and keeps the fit
#' with the highest observed-data log-likelihood, since EM only guarantees a
#' local optimum and a single start can silently return a poor one.
#'
#' @param lucid_model "early" or "parallel".
#' @param G,Z,Y,CoG,CoY Exposure, omics, outcome, and optional covariate data.
#' @param K Number of latent clusters (early: scalar; parallel: vector, one
#'   per layer).
#' @param init_omic.data.model The \code{mclust} geometric model for the
#'   omics covariances: \code{"auto"} to pick by BIC among the geometries the
#'   data can identify, a concrete model name, a per-layer vector, or
#'   \code{NULL} for mclust's full unfiltered search.
#' @param useY Whether to use the outcome in fitting (supervised vs.
#'   unsupervised).
#' @param tol,max_itr,max_tot.itr Convergence tolerance and iteration limits.
#' @param Rho_G,Rho_Z_Mu,Rho_Z_Cov LASSO penalties for exposure and omics
#'   selection.
#' @param family "normal" or "binary" outcome.
#' @param seed Random seed for initialization.
#' @param init_impute,init_par Initialization strategy for missing omics and
#'   for starting parameter values.
#' @param verbose Whether to print per-iteration progress.
#' @param relabel_by_outcome Whether to relabel clusters by outcome risk at
#'   the end of fitting (set \code{FALSE} for an upstream serial stage, which
#'   has no real outcome to relabel by). Only honoured when \code{useY =
#'   TRUE}; a fit without the outcome is always ordered by cluster size.
#' @param .hc_cache Internal. An environment memoising the hierarchical
#'   starting partition, shared across the \code{n_starts} initializations
#'   because that partition depends only on \code{Z}.
#' @param n_starts Number of independent EM initializations to run, keeping
#'   the best.
#' @param outcome_penalty For a binary outcome: \code{"none"} or
#'   \code{"firth"} (see \code{estimate_lucid()}).
#' @param Beta_ridge Ridge (weight-decay) penalty on the multinomial
#'   cluster-assignment coefficients; see \code{estimate_lucid()}.
#' @param outcome_method "auto", "pip" or "weighted"; see
#'   \code{estimate_lucid()}.
#' @param init_model Optional fitted model of the same type and dimensions to
#'   initialize from (warm start); see \code{estimate_lucid()}.
#' @return An object of class \code{early_lucid} or \code{lucid_parallel} --
#'   see \code{estimate_lucid()}'s \code{@return} for the field-by-field
#'   description, since that is this function's own output, surfaced as-is.
#' @noRd
est_lucid <-
function (lucid_model = c("early", "parallel"), G, Z, Y, CoG = NULL,
    CoY = NULL, K, init_omic.data.model = "auto", useY = TRUE,
    tol = 0.001, max_itr = 1000, max_tot.itr = 10000, Rho_G = 0,
    Rho_Z_Mu = 0, Rho_Z_Cov = 0, family = c("normal", "binary"),
    seed = 123, init_impute = c("lod", "mix"), init_par = c("mclust",
        "random"), verbose = FALSE, relabel_by_outcome = TRUE,
    n_starts = 1L, outcome_penalty = "none", Beta_ridge = 0,
    outcome_method = c("auto", "pip", "weighted"), init_model = NULL,
    .hc_cache = NULL)
{
    outcome_method <- resolve_outcome_method(outcome_method, useY)
    Beta_ridge <- check_beta_ridge(Beta_ridge)
    # est_lucid() is called directly by lucid() and boot_lucid(), which bypass
    # estimate_lucid() and so its validation; check here too rather than
    # letting an unknown geometry surface from inside mclust.
    validate_geometry_arg(init_omic.data.model)
    # ---- Multi-start selection (D10) -------------------------------------
    # Run `n_starts` independent EM initializations and keep the fit with the
    # highest observed-data log-likelihood.  EM is only guaranteed to reach a
    # local optimum, so a single start can silently return a poor solution.
    n_starts <- as.integer(n_starts)
    if (is.na(n_starts) || n_starts < 1L) {
        stop("'n_starts' should be a positive integer")
    }
    if (n_starts > 1L) {
        cl <- match.call()
        cl$n_starts <- 1L
        # The hierarchical start is a deterministic function of Z alone -- it
        # does not depend on `seed` -- so all n_starts initializations compute
        # the identical agglomeration. Hand them one shared cache instead of
        # letting each rebuild it; at d = 100 that is ~0.15 s per start saved.
        # Embedding the environment in the call is safe: environments are
        # reference objects, so eval() uses this one rather than a copy.
        if (is.null(.hc_cache)) {
            .hc_cache <- new.env(parent = emptyenv())
        }
        cl[[".hc_cache"]] <- .hc_cache
        best <- NULL
        best_loglik <- -Inf
        n_ok <- 0L
        start_loglik <- rep(NA_real_, n_starts)
        for (s in seq_len(n_starts)) {
            cl$seed <- seed + (s - 1L) * 997L
            # A warm start (init_model) is used by the first start only; the
            # others are ordinary independent initializations.
            if (s > 1L) cl$init_model <- NULL
            fit_s <- try(eval(cl, parent.frame()), silent = TRUE)
            if (inherits(fit_s, "try-error")) next
            n_ok <- n_ok + 1L
            start_loglik[s] <- fit_s$likelihood
            if (is.finite(fit_s$likelihood) && fit_s$likelihood > best_loglik) {
                best_loglik <- fit_s$likelihood
                best <- fit_s
            }
        }
        if (is.null(best)) {
            stop("All ", n_starts, " EM starts failed; try different starting seeds or 'init_par'")
        }
        best$em_control$n_starts <- n_starts
        best$em_control$n_starts_ok <- n_ok
        best$em_control$start_loglik <- start_loglik
        return(best)
    }
    init_impute <- match.arg(init_impute)
    init_par <- match.arg(init_par)
    family <- normalize_family_label(family)
    # `> 0`, not `!= 0`: a negative penalty is meaningless, and treating one as
    # "selection requested" silently handed it to glmnet/glasso.  lucid()
    # rejects negatives up front; estimate_lucid() can be called directly.
    if (Rho_G < 0 || Rho_Z_Mu < 0 || Rho_Z_Cov < 0) {
        stop("All penalties (Rho_G, Rho_Z_Mu and Rho_Z_Cov) must be >= 0.",
             call. = FALSE)
    }
    Select_G <- Rho_G > 0
    Select_Z <- Rho_Z_Mu > 0 || Rho_Z_Cov > 0
    penalty_requested <- isTRUE(Select_G) || isTRUE(Select_Z)
    if (is.null(G)) {
        stop("Input data 'G' is missing")
    }
    else {
        if (!is.matrix(G)) {
            G <- as.matrix(G)
            if (!is.numeric(G)) {
                stop("Input data 'G' should be numeric; categorical variables should be transformed into dummies")
            }
        }
    }
    if (is.null(colnames(G))) {
        Gnames <- paste0("G", 1:ncol(G))
    }
    else {
        Gnames <- colnames(G)
    }
    colnames(G) <- Gnames
    if (is.null(Y)) {
        stop("Input data 'Y' is missing")
    }
    else {
        if (!is.matrix(Y)) {
            Y <- as.matrix(Y)
            if (!is.numeric(Y)) {
                stop("Input data 'Y' should be numeric; binary outcome should be transformed them into dummies")
            }
            if (ncol(Y) > 1) {
                stop("Only continuous 'Y' or binary 'Y' is accepted")
            }
        }
    }
    if (is.null(colnames(Y))) {
        Ynames <- "outcome"
    }
    else {
        Ynames <- colnames(Y)
    }
    colnames(Y) <- Ynames
    check_complete_input(G, "G")
    check_complete_input(Y, "Y")
    check_complete_input(CoG, "CoG")
    check_complete_input(CoY, "CoY")
    check_omics_estimable(Z, "Z")
    if (is_binary_family(family)) {
        if (!(all(Y %in% c(0, 1)))) {
            stop("Binary outcome should be coded as 0 and 1")
        }
    }
    CoGnames <- NULL
    if (!is.null(CoG)) {
        if (!is.matrix(CoG)) {
            CoG <- as.matrix(CoG)
            if (!is.numeric(CoG)) {
                stop("Input data 'CoG' should be numeric; categroical variables should be transformed into dummies")
            }
        }
        if (is.null(colnames(CoG))) {
            CoGnames <- paste0("CoG", 1:ncol(CoG))
        }
        else {
            CoGnames <- colnames(CoG)
        }
        colnames(CoG) <- CoGnames
    }
    CoYnames <- NULL
    if (!is.null(CoY)) {
        if (!is.matrix(CoY)) {
            CoY <- as.matrix(CoY)
            if (!is.numeric(CoY)) {
                stop("Input data 'CoY' should be numeric; categorical variables should be transformed into dummies")
            }
        }
        if (is.null(colnames(CoY))) {
            CoYnames <- paste0("CoY", 1:ncol(CoY))
        }
        else {
            CoYnames <- colnames(CoY)
        }
        colnames(CoY) <- CoYnames
    }
    # K >= 2 is already enforced when fitting through lucid()/tune_lucid(),
    # but est_lucid() is documented and callable directly, and previously
    # skipped this check itself -- a K = 1 call reached deep EM machinery
    # before failing with an obscure error instead of this clear one.
    check_K(K)
    if (match.arg(lucid_model) == "early") {
        family <- normalize_family_label(family)
        if (is.null(Z)) {
            stop("Input data 'Z' is missing")
        }
        else {
            if (!is.matrix(Z)) {
                Z <- as.matrix(Z)
                if (!is.numeric(Z)) {
                  stop("Input data 'Z' should be numeric")
                }
            }
        }
        if (is.null(colnames(Z))) {
            Znames <- paste0("Z", 1:ncol(Z))
        }
        else {
            Znames <- colnames(Z)
        }
        N <- nrow(Y)
        dimG <- ncol(G)
        dimZ <- ncol(Z)
        dimCoG <- ifelse(is.null(CoG), 0, ncol(CoG))
        dimCoY <- ifelse(is.null(CoY), 0, ncol(CoY))
        G <- cbind(G, CoG)
        Gnames <- c(Gnames, CoGnames)
        family.list <- switch(family, normal = normal(K = K,
            dimCoY), binary = binary(K = K, dimCoY, outcome_penalty = outcome_penalty))
        Mstep_Y <- family.list$f.maxY
        switch_Y <- family.list$f.switch
        na_pattern <- check_na(Z)
        missing_summary <- summarize_missing_stats(na_pattern, lucid_model = "early")
        if (!isTRUE(verbose)) {
            cat(sprintf("Fitting LUCID early model (K = %s)...\n", paste(K, collapse = ",")))
        }
        if (na_pattern$impute_flag) {
            if (init_impute == "mix") {
                if (verbose) {
                  cat("Intializing imputation of missing values in 'Z' via the mix package \n\n")
                }
                invisible(capture.output(Z <- mix_impute(Z, seed = seed)))
                Z[na_pattern$indicator_na == 3, ] <- NA
            }
            if (init_impute == "lod") {
                if (verbose) {
                  cat("Intializing imputation of missing values in 'Z' via LOD / sqrt(2) \n\n")
                }
                Z <- apply(Z, 2, fill_data_lod)
                colnames(Z) <- Znames
            }
            # D7: rows with no observed omics value must stay NA regardless of
            # initializer.  The LOD branch fills every missing cell, which left
            # fabricated values in fit$Z for participants who were never measured.
            Z[na_pattern$indicator_na == 3, ] <- NA
        }
        warm_ok <- warm_start_ok_early(init_model, K = K,
                                       n_beta_col = dimG + dimCoG + 1L,
                                       dimZ = dimZ)
        if (!is.null(init_model) && !warm_ok) {
            warning("init_model does not match this fit's dimensions; ",
                    "using the default initialization instead.", call. = FALSE)
        }
        tot.itr <- 0
        convergence <- FALSE
        em_converged <- FALSE
        em_iter <- 0L
        loglik_trace <- numeric(0)
        dip_state <- new.env(parent = emptyenv())
        n_restart <- 0L
        # The hierarchical start depends only on Z, but it is built inside the
        # restart loop below. It is the dominant initialization cost at high
        # dimension, so memoise it across restarts rather than rebuilding it.
        # A caller (the n_starts loop) may supply a cache to share.
        hc_cache <- if (is.null(.hc_cache)) new.env(parent = emptyenv()) else .hc_cache
        while (!convergence && tot.itr <= max_tot.itr) {
            if (tot.itr > 0) {
                seed <- seed + 10
                n_restart <- n_restart + 1L
            }
            set.seed(seed)
            loglik_trace <- numeric(0)
        dip_state <- new.env(parent = emptyenv())
            res.beta <- matrix(data = runif(K * (dimG + dimCoG + 
                1)), nrow = K)
            res.beta[1, ] <- 0
            use_warm <- warm_ok && n_restart == 0L
            if (use_warm) {
                # Warm start from a fitted model (e.g. the point estimate when
                # refitting a bootstrap replicate), so the EM stays in that
                # solution's basin. A failed warm start falls back to the
                # ordinary initialization on the next restart. The geometry is
                # the one the supplied model was fitted under.
                if (verbose) {
                  cat("Initialize LUCID from the supplied init_model (warm start) \n")
                }
                res.beta <- unname(as.matrix(init_model$res_Beta))
                res.mu <- unname(as.matrix(init_model$res_Mu))
                res.sigma <- if (is.list(init_model$res_Sigma)) {
                  simplify2array(init_model$res_Sigma)
                } else {
                  init_model$res_Sigma
                }
                res.sigma <- array(res.sigma, dim = c(dimZ, dimZ, K))
                model.best <- init_model$init_omic.data.model[1]
                if (is.null(model.best) || is.na(model.best) ||
                    identical(model.best, "auto")) {
                  model.best <- resolve_geometry_without_fit(
                    if (is.null(init_omic.data.model)) "EEV" else init_omic.data.model,
                    d = dimZ, K = K, n = nrow(Z), verbose = FALSE)
                }
            }
            else if (init_par == "mclust") {
                if (verbose) {
                  cat("Initialize LUCID with mclust based on inclusion probabilities given by mclust \n")
                }
                Z_obs <- Z[na_pattern$indicator_na != 3, , drop = FALSE]
                init_cand <- geometry_candidates(init_omic.data.model,
                  d = ncol(Z_obs), K = K, n = nrow(Z_obs))
                init_start <- robust_hc_pairs(Z_obs, cache = hc_cache,
                  key = 1L)
                invisible(capture.output(mclust.fit <- Mclust(Z_obs, G = K,
                  modelNames = init_cand, initialization = list(hcPairs = init_start$hcPairs,
                    subset = init_start$subset))))
                if (is.null(mclust.fit)) {
                  stop("mclust failed for specified model - please set init_omic.data.model to `NULL` to conduct automatic model selection ")
                }
                # Always adopt the geometry mclust actually fitted. Taking the
                # argument back instead was a defect: `modelNames` accepts a
                # vector and BIC-selects among it, so the argument is not
                # necessarily the answer, and a vector reached
                # mclust::mstep() -- whose switch(EXPR = modelName, ...) fails
                # with "EXPR must be a length 1 vector". It also reaches
                # fit$init_omic.data.model, where summary() needs length 1 for
                # the BIC parameter count and boot_lucid() reads it back to
                # refit. Mirrors `resolved` in initialize_Mu_Sigma().
                model.best <- mclust.fit$modelName
                res.mu <- t(mclust.fit$parameters$mean)
                res.sigma <- mclust.fit$parameters$variance$sigma
            }
            else {
                if (verbose) {
                  cat("Initialize LUCID with random values from uniform distribution \n")
                }
                if (is.null(init_omic.data.model)) {
                  model.best <- "EEV"
                  if (verbose) {
                    cat("GMM model for LUCID is not specified, 'EEV' model is used by default \n")
                  }
                }
                else {
                  # A random start has no mclust fit to BIC-select from, so
                  # "auto" cannot mean "whatever BIC prefers" here. Keep the
                  # historical EEV when the data can identify it, and otherwise
                  # take the richest geometry that it can.
                  model.best <- resolve_geometry_without_fit(init_omic.data.model,
                    d = dimZ, K = K, n = nrow(Z), verbose = verbose)
                }
                res.mu <- matrix(runif(dimZ * K, min = -0.5,
                  max = 0.5), nrow = K)
                res.sigma <- gen_cov_matrices(dimZ = dimZ, K = K)
            }
            res.gamma <- family.list$initial.gamma(K, dimCoY)
            if (use_warm && isTRUE(useY) && isTRUE(init_model$useY) &&
                !is.null(init_model$res_Gamma$beta) &&
                length(init_model$res_Gamma$beta) == length(res.gamma$beta)) {
                res.gamma <- init_model$res_Gamma
            }
            if (verbose) {
                cat("Fitting Early Integration LUCID model", 
                  paste0("(", "K = ", K, ", Rho_G = ", Rho_G, 
                    ", Rho_Z_Mu = ", Rho_Z_Mu, ", Rho_Z_Cov = ", 
                    Rho_Z_Cov, ")"), "\n")
            }
            res.loglik <- -Inf
            itr <- 0
            restart_needed <- FALSE
            # The E-step computed at the end of an iteration (at Theta^(t+1),
            # after any I-step) is bit-for-bit what the next iteration's opening
            # E-step would recompute -- same parameters, same Z, and Estep_early()
            # does not depend on `itr`. Carry it forward to skip one full E-step
            # (the per-cluster Cholesky / density evaluation) per iteration.
            carried.likelihood <- NULL
            while (!convergence && itr <= max_itr) {
                itr <- itr + 1
                tot.itr <- tot.itr + 1
                check.gamma <- TRUE
                if (is.null(carried.likelihood)) {
                  new.likelihood <- Estep_early(beta = res.beta,
                    mu = res.mu, sigma = res.sigma, gamma = res.gamma,
                    G = G, Z = Z, Y = Y, CoY = CoY, N = N, K = K,
                    family.list = family.list, itr = itr, useY = useY,
                    dimCoY = dimCoY, ind.na = na_pattern$indicator_na)
                } else {
                  new.likelihood <- carried.likelihood
                }
                res.r <- t(apply(new.likelihood, 1, lse_vec))
                if (!all(is.finite(res.r))) {
                  if (verbose) {
                    cat("iteration", itr, ": EM algorithm collapsed: invalid estiamtes due to over/underflow, try LUCID with another seed \n")
                  }
                  restart_needed <- TRUE
                  break
                }
                else {
                  if (isTRUE(verbose)) {
                    cat("iteration", itr, ": E-step finished.\n")
                  }
                }
                invisible(capture.output(new.beta <- Mstep_G(G = G, 
                  r = res.r, selectG = Select_G, penalty = Rho_G, 
                  dimG = dimG, dimCoG = dimCoG, K = K, decay = Beta_ridge)))
                new.mu.sigma <- Mstep_Z(Z = Z, r = res.r, selectZ = Select_Z, 
                  penalty.mu = Rho_Z_Mu, penalty.cov = Rho_Z_Cov, 
                  model.name = model.best, K = K, ind.na = na_pattern$indicator_na, 
                  mu = res.mu)
                if (is.null(new.mu.sigma$mu)) {
                  if (verbose) {
                    cat("variable selection failed, try LUCID with another seed \n")
                  }
                  restart_needed <- TRUE
                  break
                }
                if (useY) {
                  new.gamma <- Mstep_Y(Y = Y, r = res.r, CoY = CoY, 
                    K = K, CoYnames)
                  check.gamma <- all(is.finite(c(new.gamma$beta, new.gamma$sigma)))
                }
                if (na_pattern$impute_flag) {
                  # The I-step maximizes the weighted Gaussian density with the
                  # responsibilities held fixed, so those weights must be the
                  # posterior at the SAME parameters used for the density.
                  # Algorithm 1 reuses r from the E-step at Theta^(t) while the
                  # density already uses Theta^(t+1); that mismatch breaks the
                  # ascent guarantee and made the observed log-likelihood dip by
                  # small amounts late in the run.  Recompute r at Theta^(t+1)
                  # first, which restores monotonicity and leaves the converged
                  # solution unchanged (the two coincide at a fixed point).
                  istep.r <- t(apply(Estep_early(
                    beta = new.beta, mu = new.mu.sigma$mu,
                    sigma = new.mu.sigma$sigma,
                    gamma = if (useY) new.gamma else res.gamma,
                    G = G, Z = Z, Y = Y, CoY = CoY, N = N, K = K,
                    family.list = family.list, itr = itr, useY = useY,
                    dimCoY = dimCoY, ind.na = na_pattern$indicator_na
                  ), 1, lse_vec))
                  if (all(is.finite(istep.r))) {
                    Z <- Istep_Z(Z = Z, p = istep.r, mu = new.mu.sigma$mu,
                      sigma = new.mu.sigma$sigma, index = na_pattern$index,
                      lucid_model = "early")
                  } else {
                    Z <- Istep_Z(Z = Z, p = res.r, mu = new.mu.sigma$mu,
                      sigma = new.mu.sigma$sigma, index = na_pattern$index,
                      lucid_model = "early")
                  }
                }
                check.value <- all(is.finite(new.beta), is.finite(unlist(new.mu.sigma)), 
                  check.gamma)
                if (!check.value) {
                  if (verbose) {
                    cat("iteration", itr, ": Invalid estimates, try LUCID with another seed \n")
                  }
                  restart_needed <- TRUE
                  break
                }
                else {
                  res.beta <- new.beta
                  res.mu <- new.mu.sigma$mu
                  res.sigma <- new.mu.sigma$sigma
                  if (useY) {
                    res.gamma <- new.gamma
                  }
                  updated.likelihood <- Estep_early(
                    beta = res.beta, mu = res.mu, sigma = res.sigma,
                    gamma = res.gamma, G = G, Z = Z, Y = Y, CoY = CoY,
                    N = N, K = K, family.list = family.list, itr = itr + 1L,
                    useY = useY, dimCoY = dimCoY,
                    ind.na = na_pattern$indicator_na
                  )
                  # hand this E-step to the next iteration's opening step
                  carried.likelihood <- updated.likelihood
                  res.r <- t(apply(updated.likelihood, 1, lse_vec))
                  raw.loglik <- observed_loglik(updated.likelihood)
                  # `new.loglik` is the PENALIZED objective -- what the penalized
                  # EM actually ascends, so it drives the convergence/dip checks
                  # below. `loglik_trace` and the stored `$likelihood` are the
                  # unpenalized observed-data log-likelihood (`raw.loglik`), so
                  # the trace has one meaning across model types and its last
                  # value equals `$likelihood`.
                  # Beta_ridge (nnet's weight decay) is part of the objective
                  # the G -> X M-step maximizes, so it is subtracted too.
                  new.loglik <- raw.loglik - early_penalty_value(
                    res.beta, res.mu, res.sigma, Rho_G, Rho_Z_Mu,
                    Rho_Z_Cov, dimG
                  ) - (if (Select_G) 0 else ridge_penalty_value(res.beta, Beta_ridge))
                  if (isTRUE(verbose)) {
                    if (Select_G | Select_Z) {
                      cat(sprintf("iteration %d: penalized log-likelihood = %.3f (observed-data = %.3f)\n",
                                  itr, new.loglik, raw.loglik))
                    }
                    else {
                      cat(sprintf("iteration %d: log-likelihood = %.3f\n",
                                  itr, new.loglik))
                    }
                  }
                  loglik_trace <- c(loglik_trace, raw.loglik)
                  # The I-step is a majorization step, not a true M-step, so
                  # under sporadic missingness the observed log-likelihood can
                  # dip by a small, bounded amount without indicating a real
                  # problem (measured worst case ~-0.16 in the test suite);
                  # without imputation the ascent should hold to numerical
                  # tolerance. Anything past that slack is flagged.
                  # Selection-driven M-steps (glasso for Rho_Z_Cov, thresholding
                  # for Rho_G/Rho_Z_Mu) are not a guaranteed ascent step either,
                  # and empirically dip by comparable amounts to the I-step
                  # (observed up to ~-0.41 in the test suite) -- both regimes
                  # get the wider slack. Even without either, floating-point
                  # accumulation (e.g. a downstream serial stage whose "G" is a
                  # continuous posterior probability rather than a clean
                  # indicator) can produce dips of a few thousandths, so the
                  # "clean" slack is a small multiple of tol rather than tol
                  # itself.
                  dip_slack <- if (isTRUE(na_pattern$impute_flag) || penalty_requested) 0.5 else max(tol, 0.01)
                  if (is.finite(res.loglik) && is.finite(new.loglik) &&
                      new.loglik < res.loglik - dip_slack) {
                    warn_loglik_dip("early", itr, res.loglik, new.loglik,
                                    approx = isTRUE(na_pattern$impute_flag) ||
                                      penalty_requested,
                                    state = dip_state)
                  }
                  if (check_convergence(res.loglik, new.loglik, abs_tol = tol)) {
                    convergence <- TRUE
                    em_converged <- TRUE
                    em_iter <- itr
                    if (verbose) {
                      cat("Success: LUCID early model converged!",
                        "\n\n")
                    }
                  }
                  res.loglik <- new.loglik
                }
            }
            if (!convergence && !restart_needed) {
                warning("LUCID early model reached max_itr = ", max_itr,
                        " without meeting the convergence tolerance (tol = ", tol,
                        "); returning the latest estimates. Inspect fit$em_control$converged.",
                        call. = FALSE)
                em_converged <- FALSE
                em_iter <- itr
                convergence <- TRUE
            }
        }
        # `carried.likelihood` (post-loop) is exactly this same E-step: the
        # last completed iteration evaluated it at res.beta/res.mu/res.sigma/
        # res.gamma and the current Z, none of which change between the end
        # of the loop and here, so reuse it instead of recomputing (the
        # second half of the redundant-E-step fix described in NEWS.md).
        res.likelihood <- if (!is.null(carried.likelihood)) {
            carried.likelihood
        } else {
            Estep_early(beta = res.beta, mu = res.mu,
                sigma = res.sigma, gamma = res.gamma, G = G, Z = Z,
                Y = Y, family.list = family.list, itr = itr, CoY = CoY,
                N = N, K = K, dimCoY = dimCoY, useY = useY, ind.na = na_pattern$indicator_na)
        }
        res.r <- t(apply(res.likelihood, 1, lse_vec))
        if (!useY) {
            res.gamma <- Mstep_Y(Y = Y, r = res.r, CoY = CoY,
                K = K, CoYnames = CoYnames)
        }
        res.loglik <- observed_loglik(res.likelihood)
        warn_loglik_dip_summary(dip_state)
        pars <- if (isTRUE(relabel_by_outcome) && isTRUE(useY)) {
            switch_Y(beta = res.beta, mu = res.mu, sigma = res.sigma,
                     gamma = res.gamma, K = K)
        } else {
            # Clusters estimated without the outcome are labelled without it
            # too: deterministically by expected cluster size (largest =
            # cluster 1; near-ties by the omics means, omics_order_index()),
            # so the labels -- and every coefficient reported against them --
            # depend neither on the seed, nor on which outcome is attached,
            # nor on feature order. See size_order_index().
            relabel_early_parameters(beta = res.beta, mu = res.mu,
                                     sigma = res.sigma, gamma = res.gamma, K = K,
                                     index = size_order_index(res.r, res.mu))
        }
        res.r <- res.r[, pars$index]
        if (!useY && identical(outcome_method, "pip")) {
            # Outcome model on the (relabelled) posterior probabilities; see
            # fit_pip_outcome().
            pars$gamma <- fit_early_outcome_pip(Y = Y, r = res.r, CoY = CoY,
                K = K, CoYnames = CoYnames, family = family,
                outcome_penalty = outcome_penalty)
        }
        separation <- detect_separation(pars$beta, G)
        if (isTRUE(separation)) {
            warning("LUCID early model: the cluster-assignment (G -> X) model ",
                    "shows signs of separation (|coefficient| > 10 or fitted ",
                    "probabilities of 0/1); its coefficients are not reliably ",
                    "estimable. Consider Beta_ridge > 0.", call. = FALSE)
        }
        colnames(pars$beta) <- c("intercept", Gnames)
        colnames(pars$mu) <- Znames
        if (Select_G) {
            beta_exposure <- pars$beta[, 1 + seq_len(dimG), drop = FALSE]
            coef_range <- apply(beta_exposure, 2, function(x) diff(range(x)))
            selectG <- as.logical(abs(coef_range) > 0.001)
        }
        else {
            selectG <- rep(TRUE, dimG)
        }
        if (Select_Z) {
            # A feature is deselected when the L1 penalty on mu drove its mean
            # to zero in EVERY cluster -- Eq 18's "omic variables whose effect
            # estimates are 0 across all latent clusters".  This used to test
            # whether the cluster means DIFFER (range > 0.001), which also
            # deselected (and then dropped from the refit) a feature whose
            # means are equal but large, i.e. one the penalty had not shrunk at
            # all.  The parallel M-step always used the zero rule
            # (Mstep_XtoZ()), so the two strategies now agree.
            selectZ <- apply(abs(pars$mu) > 0.001, 2, any)
        }
        else {
            selectZ <- rep(TRUE, dimZ)
        }
        if (useY && is_binary_family(family) &&
            .flag_binary_outcome_separation(pars$gamma$beta, "^LC[0-9]+$")) {
          warning("LUCID early model: at least one cluster's outcome ",
                  "coefficient is extreme (|log-odds| > 10), the classic ",
                  "signature of (quasi-)complete separation between ",
                  "cluster membership and Y -- likely at small N. The ",
                  "reported odds ratio and its bootstrap CI for that ",
                  "coefficient are not reliable point/interval estimates. ",
                  "Consider fewer clusters, more data, or a penalized ",
                  "outcome model.", call. = FALSE)
        }
        if (isTRUE(verbose)) {
            if (penalty_requested) {
                cat(sprintf("Finished LUCID early model: observed-data log-likelihood = %.3f; selected G = %d/%d; selected Z = %d/%d.\n\n",
                    res.loglik, sum(selectG), length(selectG), sum(selectZ), length(selectZ)))
            }
            else {
                cat(sprintf("Finished LUCID early model: log-likelihood = %.3f.\n\n",
                    res.loglik))
            }
        }
        else {
            if (penalty_requested) {
                cat(sprintf("Finished LUCID early model. Selected G: %d/%d; Selected Z: %d/%d.\n", 
                    sum(selectG), length(selectG), sum(selectZ), length(selectZ)))
            }
            else {
                cat("Finished LUCID early model.\n")
            }
        }
        results <- list(res_Beta = pars$beta, res_Mu = pars$mu, 
            res_Sigma = pars$sigma, res_Gamma = pars$gamma, K = K, 
            var.names = list(Gnames = Gnames, Znames = Znames, 
                Ynames = Ynames), init_omic.data.model = model.best, 
            likelihood = res.loglik, inclusion.p = res.r, family = family, 
            select = list(selectG = selectG, selectZ = selectZ), 
            useY = useY, Z = Z, init_impute = init_impute, init_par = init_par,
            Rho = list(Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov),
            outcome_penalty = outcome_penalty,
            Beta_ridge = Beta_ridge, outcome_method = outcome_method,
            missing_summary = .attach_imputation_quality(
                missing_summary, Z, na_pattern$index, "early"),
            em_control = list(tol = tol, max_itr = max_itr, max_tot.itr = max_tot.itr,
                converged = em_converged, n_iter = em_iter,
                n_restart = n_restart, loglik_trace = loglik_trace,
                n_starts = 1L, n_starts_ok = 1L,
                warm_start = isTRUE(warm_ok) && n_restart == 0L,
                separation = separation))
        class(results) <- c("early_lucid")
        return(results)
    }
    else {
        if (is.null(Z)) {
            stop("Input data 'Z' is missing")
        }
        if (!is.list(Z)) {
            stop("Input data 'Z' should be a list for LUCID in Parallel!")
        }
        else {
            for (i in 1:length(Z)) {
                if (!is.matrix(Z[[i]])) {
                  Z[[i]] <- as.matrix(Z[[i]])
                  if (!is.numeric(Z[[i]])) {
                    stop("Input data 'Z' should be numeric")
                  }
                }
            }
        }
        Znames <- vector("list", length(Z))
        for (i in 1:length(Z)) {
            if (is.null(colnames(Z[[i]]))) {
                Znames[[i]] <- paste0("Z_", i, "_", 1:ncol(Z[[i]]))
            }
            else {
                Znames[[i]] <- colnames(Z[[i]])
            }
        }
        N <- nrow(G)
        nOmics <- length(Z)
        nG <- ncol(G)
        nZ <- as.integer(sapply(Z, ncol))
        family <- to_parallel_family(family)
        # NULL means "let mclust choose", and is resolved per layer at
        # initialization below. A single name applies to every layer; a
        # per-layer vector is recycled to exactly one entry per layer
        # (`rep()` would have squared its length).
        modelNames <- if (is.null(init_omic.data.model)) {
            NULL
        } else {
            rep_len(init_omic.data.model, length(K))
        }
        dimCoG <- ifelse(is.null(CoG), 0, ncol(CoG))
        dimCoY <- ifelse(is.null(CoY), 0, ncol(CoY))
        if (!is.null(CoG)) {
            G <- cbind(G, CoG)
            Gnames <- c(Gnames, CoGnames)
        }
        na_pattern <- vector("list", nOmics)
        for (i in 1:nOmics) {
            na_pattern[[i]] <- check_na(Z[[i]])
            if (na_pattern[[i]]$impute_flag) {
                if (init_impute == "mix") {
                  if (verbose) {
                    cat("Intializing imputation of missing values in 'Z' via the mix package \n\n")
                  }
                  invisible(capture.output(Z[[i]] <- mix_impute(Z[[i]], seed = seed)))
                  Z[[i]][na_pattern[[i]]$indicator_na == 3, ] <- NA
                }
                if (init_impute == "lod") {
                  if (verbose) {
                    cat("Intializing imputation of missing values in 'Z' via LOD / sqrt(2) \n\n")
                  }
                  Z[[i]] <- apply(Z[[i]], 2, fill_data_lod)
                  colnames(Z[[i]]) <- Znames[[i]]
                }
                # D7: see the early branch
                Z[[i]][na_pattern[[i]]$indicator_na == 3, ] <- NA
            }
        }
        missing_summary <- summarize_missing_stats(list(index = lapply(na_pattern, `[[`, "index"), 
            indicator_na = lapply(na_pattern, `[[`, "indicator_na")), lucid_model = "parallel")
        if (!isTRUE(verbose)) {
            cat(sprintf("Fitting LUCID parallel model (%d layers)...\n", nOmics))
        }
        warm_ok <- warm_start_ok_parallel(init_model, K = K,
                                          n_beta_col = ncol(G) + 1L, nZ = nZ)
        if (!is.null(init_model) && !warm_ok) {
            warning("init_model does not match this fit's dimensions; ",
                    "using the default initialization instead.", call. = FALSE)
        }
        tot.itr <- 0
        flag_converge <- FALSE
        em_converged <- FALSE
        em_iter <- 0L
        loglik_trace <- numeric(0)
        dip_state <- new.env(parent = emptyenv())
        n_restart <- 0L
        # Memoised per layer across restarts and n_starts; see the early branch.
        hc_cache <- if (is.null(.hc_cache)) new.env(parent = emptyenv()) else .hc_cache
        while (!flag_converge && tot.itr <= max_tot.itr) {
            if (tot.itr > 0) {
                n_restart <- n_restart + 1L
            }
            if (tot.itr > 0) {
                seed <- seed + 10
            }
            set.seed(seed)
            use_warm <- warm_ok && n_restart == 0L
            if (use_warm) {
                # Warm start from a fitted model (see the early branch). The
                # initial responsibilities are the E-step at the supplied
                # parameters without Y, used only to initialize Gamma.
                if (verbose) {
                  cat("Initialize LUCID from the supplied init_model (warm start) \n")
                }
                Mu <- lapply(init_model$res_Mu, function(m) unname(as.matrix(m)))
                Sigma <- init_model$res_Sigma
                Beta <- lapply(init_model$res_Beta$Beta, function(b) {
                  b <- as.matrix(b)
                  colnames(b) <- c("(Intercept)", colnames(G))
                  b
                })
                warm_geom <- init_model$init_omic.data.model
                modelNames <- if (!is.null(warm_geom) && !any(warm_geom %in% "auto")) {
                  rep_len(warm_geom, nOmics)
                } else {
                  vapply(seq_len(nOmics), function(i) resolve_geometry_without_fit(
                    if (is.null(modelNames)) "EEV" else modelNames[i],
                    d = nZ[i], K = K[i], n = nrow(Z[[i]])), character(1))
                }
                warm_array <- Estep(G = G, Z = Z, Y = Y, Beta = Beta, Mu = Mu,
                  Sigma = Sigma, Delta = list(K = K), family = family,
                  useY = FALSE, na_pattern = na_pattern, CoY = CoY)
                warm_r <- Estep_to_r(warm_array, K = K, N = N)
                init_z <- lapply(seq_len(nOmics), function(i) compute_res_r(warm_r, N, i))
            }
            else if (init_par == "mclust") {
                Mu_Sigma <- initialize_Mu_Sigma(K = K, Z = Z, modelNames = modelNames,
                  na_pattern = na_pattern, hc_cache = hc_cache)
                Mu <- Mu_Sigma$Mu
                Sigma <- Mu_Sigma$Sigma
                init_z <- Mu_Sigma$z
                # Adopt whatever mclust selected per layer. Without this the
                # M-step below receives modelNames = NULL and mclust::mstep()
                # fails on `switch(EXPR = modelName, ...)`, so the documented
                # automatic selection was unusable for the parallel model.
                modelNames <- Mu_Sigma$modelNames
            }
            else {
                if (is.null(modelNames)) {
                  # Random initialization has no mclust fit to select from, so
                  # fall back to the same default the early path uses.
                  modelNames <- rep("EEV", nOmics)
                  if (verbose) {
                    cat("GMM model for LUCID is not specified, 'EEV' model is used by default \n")
                  }
                }
                else {
                  # Same reasoning per layer: "auto" has no BIC to consult on a
                  # random start, so resolve it to a concrete name before the
                  # M-step sees it.
                  modelNames <- vapply(seq_len(nOmics), function(i) resolve_geometry_without_fit(modelNames[i],
                    d = nZ[i], K = K[i], n = nrow(Z[[i]]), verbose = verbose &&
                      i == 1L), character(1))
                }
                Mu <- initialize_Mu(K = K, nZ = nZ)
                Sigma <- initialize_Sigma(K = K, nZ = nZ)
                init_z <- vector(mode = "list", length = nOmics)
                for (i in 1:nOmics) {
                  temp_z <- matrix(runif(N * K[i]), nrow = N, ncol = K[i])
                  init_z[[i]] <- t(apply(temp_z, 1, function(x) x/sum(x)))
                }
            }
            if (!use_warm) {
                Beta <- vector(mode = "list", length = nOmics)
                for (i in 1:nOmics) {
                  invisible(capture.output(temp_fit <- nnet::multinom(init_z[[i]] ~
                    G)))
                  Beta[[i]] <- coef(temp_fit)
                }
            }
            Gamma <- if (use_warm && isTRUE(useY) && isTRUE(init_model$useY) &&
                         !is.null(init_model$res_Gamma$Gamma) &&
                         identical(as.integer(init_model$res_Gamma$Gamma$K), as.integer(K))) {
                init_model$res_Gamma$Gamma
            } else {
                initialize_Delta(K = K, CoY = CoY, family = family,
                  z = init_z, Y = Y)
            }
            loglik <- -Inf
            if (verbose) {
                cat("Fitting LUCID in Parallel model", paste0("(", 
                  "K = ", K, ", Rho_G = ", Rho_G, ", Rho_Z_Mu = ", 
                  Rho_Z_Mu, ", Rho_Z_Cov = ", Rho_Z_Cov, ")"), 
                  "\n")
            }
            itr <- 0
            loglik_update <- -Inf
            restart_needed <- FALSE
            # Carry the end-of-iteration E-step (at Theta^(t+1), post I-step)
            # into the next iteration's opening E-step: identical inputs, and
            # Estep() has no iteration-dependent term, so it saves one full
            # E-step (the per-cluster eigen / density work) per iteration.
            carried_array <- NULL
            # `max(max_itr, 1L)`, not `max_itr`: with max_itr = 0 the loop
            # must still run once, exactly like the early-model branch's
            # `itr <= max_itr` bound does (itr starts at 0, so `0 <= 0` still
            # enters the loop there). Without this, max_itr = 0 skips the
            # loop entirely and res_Beta/res_Mu_Sigma/Estep_r below are never
            # assigned, crashing with "object 'res_Beta' not found" instead
            # of returning a (warned-about) latest estimate like every other
            # max_itr-exhaustion case. For max_itr >= 1 this is unchanged.
            while (!flag_converge & itr < max(max_itr, 1L)) {
                itr <- itr + 1
                tot.itr <- tot.itr + 1
                if (is.null(carried_array)) {
                  Estep_array <- Estep(G = G, Z = Z, Y = Y, Beta = Beta,
                    Mu = Mu, Sigma = Sigma, Delta = Gamma, family = family,
                    useY = useY, na_pattern = na_pattern, CoY = CoY)
                } else {
                  Estep_array <- carried_array
                }
                Estep_r <- Estep_to_r(Estep_array = Estep_array,
                  K = K, N = N)
                if (!all(is.finite(Estep_r))) {
                  if (verbose) {
                    cat("iteration", itr, ": EM algorithm collapsed: invalid estiamtes due to over/underflow, try LUCID with another seed \n")
                  }
                  restart_needed <- TRUE
                  break
                }
                else {
                  if (isTRUE(verbose)) {
                    cat("iteration", itr, ": E-step finished.\n")
                  }
                }
                res_Beta <- Mstep_GtoX(G = G, r = Estep_r, selectG = Select_G,
                  penalty = Rho_G, K = K, N = N, dimG_exposure = nG,
                  decay = Beta_ridge)
                res_Mu_Sigma <- Mstep_XtoZ(Z = Z, r = Estep_r, 
                  K = K, modelNames = modelNames, N = N, na_pattern = na_pattern, 
                  selectZ = Select_Z, penalty.mu = Rho_Z_Mu, penalty.cov = Rho_Z_Cov,
                  mu = Mu)
                if (useY) {
                  res_Gamma <- Mstep_XtoY(Y = Y, CoY = CoY, r = Estep_r,
                    K = K, N = N, family = family, outcome_penalty = outcome_penalty)
                }
                if (is.null(res_Mu_Sigma$Mu)) {
                  if (verbose) {
                    cat("variable selection failed, try LUCID with another seed \n")
                  }
                  restart_needed <- TRUE
                  break
                }
                  check.value <- all(is.finite(unlist(res_Beta$Beta)),
                  is.finite(unlist(res_Mu_Sigma$Mu)), if (useY) {
                    is.finite(c(res_Gamma$Gamma$coef, res_Gamma$Gamma$sd))
                  })
                if (!check.value) {
                  if (verbose) {
                    cat("iteration", itr, ": Invalid estimates, try LUCID with another seed \n")
                  }
                  restart_needed <- TRUE
                  break
                }
                else {
                  Beta <- res_Beta$Beta
                  Mu <- res_Mu_Sigma$Mu
                  Sigma <- res_Mu_Sigma$Sigma
                  if (useY) {
                    Gamma <- res_Gamma$Gamma
                  }
                }
                # Recompute responsibilities at the UPDATED parameters before
                # the I-step, for the same ascent reason as the early path.
                istep_array <- try(Estep(G = G, Z = Z, Y = Y, Beta = Beta,
                  Mu = Mu, Sigma = Sigma, Delta = Gamma, family = family,
                  useY = useY, na_pattern = na_pattern, CoY = CoY), silent = TRUE)
                istep_r <- if (inherits(istep_array, "try-error")) {
                  Estep_r
                } else {
                  tmp <- Estep_to_r(istep_array, K = K, N = N)
                  if (all(is.finite(tmp))) tmp else Estep_r
                }
                post.p <- vector(mode = "list", length = nOmics)
                for (i in 1:nOmics) {
                  post.p[[i]] = compute_res_r(r = istep_r, N = N, 
                    layer = i)
                }
                for (i in 1:nOmics) {
                  if (na_pattern[[i]]$impute_flag) {
                    Z[[i]] <- Istep_Z(Z = Z[[i]], p = post.p[[i]], 
                      mu = Mu[[i]], sigma = Sigma[[i]], index = na_pattern[[i]]$index, 
                      lucid_model = "parallel")
                  }
                }
                updated_array <- Estep(G = G, Z = Z, Y = Y, Beta = Beta,
                  Mu = Mu, Sigma = Sigma, Delta = Gamma, family = family,
                  useY = useY, na_pattern = na_pattern, CoY = CoY)
                # reused as the next iteration's opening E-step
                carried_array <- updated_array
                Estep_r <- Estep_to_r(updated_array, K = K, N = N)
                raw_loglik_update <- cal_loglik(Estep_array = updated_array)
                # Ascend the PENALIZED objective, as the early branch does.
                # The convergence and dip checks used the unpenalized value
                # while the M-step maximized the penalized one, so every
                # penalized parallel fit reported a "log-likelihood decreased
                # ... numerical problem" warning for a decrease that is simply
                # what penalization does -- and the dip check was then widened
                # to 0.5 to hide it, which also hid real problems.
                # Beta_ridge (nnet's weight decay) is part of the objective the
                # G -> X M-step maximizes, so it enters the objective too.
                loglik_update <- raw_loglik_update - parallel_penalty_value(
                  Beta, Mu, Sigma, Rho_G, Rho_Z_Mu, Rho_Z_Cov, nG
                ) - (if (Select_G) 0 else ridge_penalty_value(Beta, Beta_ridge))
                if (isTRUE(verbose)) {
                  if (penalty_requested) {
                    cat(sprintf("iteration %d: penalized log-likelihood = %.3f (observed-data = %.3f)\n",
                                itr, loglik_update, raw_loglik_update))
                  } else {
                    cat(sprintf("iteration %d: log-likelihood = %.3f\n", itr, loglik_update))
                  }
                }
                # The trace is always the unpenalized observed-data value, for
                # every model type (see NEWS 3.2.1).
                loglik_trace <- c(loglik_trace, raw_loglik_update)
                # Same rationale as the early path: the I-step is a
                # majorization step, so a bounded dip under sporadic
                # missingness is expected (measured worst case ~-0.04 in the
                # test suite) and only a decrease beyond that slack is flagged.
                # Same rationale as the early path (see comment there): a
                # selection-driven M-step is not a guaranteed ascent either,
                # so it gets the same wider slack as the I-step regime, and the
                # "clean" slack allows for ordinary floating-point noise.
                # The check is now on the penalized objective (above), which
                # removed the spurious warnings a Rho_G-only fit used to emit.
                # The mu/Sigma updates remain approximate maximizers of it
                # (est_mu() is a single coordinate sweep; glasso takes the
                # covariance about the PREVIOUS mean), so the penalized regime
                # still needs the wider slack -- and when it is exceeded, the
                # message must say what that actually means.
                .approx_regime <- any(vapply(na_pattern,
                                             function(np) isTRUE(np$impute_flag),
                                             logical(1))) || penalty_requested
                dip_slack <- if (.approx_regime) 0.5 else max(tol, 0.01)
                if (is.finite(loglik) && is.finite(loglik_update) &&
                    loglik_update < loglik - dip_slack) {
                  warn_loglik_dip("parallel", itr, loglik, loglik_update,
                                  approx = .approx_regime, state = dip_state)
                }
                if (check_convergence(loglik, loglik_update, abs_tol = tol)) {
                  flag_converge <- TRUE
                  em_converged <- TRUE
                  em_iter <- itr
                  if (verbose) {
                    cat("Success: LUCID parallel model converged!",
                      "\n\n")
                  }
                }
                else {
                  loglik <- loglik_update
                }
            }
            if (!flag_converge && !restart_needed) {
                warning("LUCID parallel model reached max_itr = ", max_itr,
                        " without meeting the convergence tolerance (tol = ", tol,
                        "); returning the latest estimates. Inspect fit$em_control$converged.",
                        call. = FALSE)
                em_converged <- FALSE
                em_iter <- itr
                flag_converge <- TRUE
            }
        }
        selectG_layer <- res_Beta$selectG
        if (is.list(selectG_layer) && length(selectG_layer) > 0) {
            selectG <- Reduce("|", selectG_layer)
        }
        else {
            selectG <- selectG_layer
        }
        selectZ <- res_Mu_Sigma$selectZ
        if (!useY) {
            # Same reuse as the early-model branch: Gamma is never updated
            # inside the loop when useY is FALSE, so carried_array (evaluated
            # at the same Beta/Mu/Sigma/Gamma/Z/useY=FALSE at the end of the
            # last completed iteration) is already this E-step.
            Estep_array <- if (!is.null(carried_array)) {
              carried_array
            } else {
              Estep(G = G, Z = Z, Y = Y, Beta = Beta,
                Mu = Mu, Sigma = Sigma, Delta = Gamma, family = family,
                useY = FALSE, na_pattern = na_pattern, CoY = CoY)
            }
            Estep_r <- Estep_to_r(Estep_array = Estep_array, K = K, N = N)
            res_Gamma <- Mstep_XtoY(Y = Y, CoY = CoY, r = Estep_r,
                K = K, N = N, family = family, outcome_penalty = outcome_penalty)
            Gamma <- res_Gamma$Gamma
            loglik_update <- cal_loglik(Estep_array = Estep_array)
            raw_loglik_update <- loglik_update
        }
        relabeled <- if (isTRUE(relabel_by_outcome) && isTRUE(useY)) {
            relabel_parallel_parameters(Beta = Beta, Mu = Mu, Sigma = Sigma,
                Delta = Gamma, r = Estep_r, K = K, selectZ = selectZ)
        } else {
            # Clusters estimated without the outcome: deterministic ordering
            # by expected cluster size within each layer (see the early
            # branch and size_order_index()).
            relabel_parallel_parameters(Beta = Beta, Mu = Mu, Sigma = Sigma,
                Delta = Gamma, r = Estep_r, K = K, selectZ = selectZ,
                permutations = lapply(seq_along(K), function(i) {
                  size_order_index(compute_res_r(Estep_r, N, i), Mu[[i]])
                }))
        }
        Beta <- relabeled$Beta
        res_Beta$Beta <- Beta
        Mu <- relabeled$Mu
        Sigma <- relabeled$Sigma
        Gamma <- relabeled$Delta
        Estep_r <- relabeled$r
        selectZ <- relabeled$selectZ
        res_Gamma <- list(fit = Gamma$fit, Gamma = Gamma)
        post.p <- lapply(seq_along(K), function(i) compute_res_r(Estep_r, N, i))
        if (!useY && identical(outcome_method, "pip")) {
            # Outcome model on the (relabelled) posterior probabilities; see
            # fit_pip_outcome().
            res_Gamma <- fit_parallel_outcome_pip(Y = Y, post_p = post.p, K = K,
                family = family, CoY = CoY, outcome_penalty = outcome_penalty)
            Gamma <- res_Gamma$Gamma
        }
        separation <- vapply(seq_along(K), function(i) {
            isTRUE(detect_separation(Beta[[i]], G))
        }, logical(1))
        if (any(separation)) {
            warning("LUCID parallel model: the cluster-assignment (G -> X) model ",
                    "of layer(s) ", paste(which(separation), collapse = ", "),
                    " shows signs of separation (|coefficient| > 10 or fitted ",
                    "probabilities of 0/1); those coefficients are not reliably ",
                    "estimable. Consider Beta_ridge > 0.", call. = FALSE)
        }
        warn_loglik_dip_summary(dip_state)
        # $likelihood is the observed-data log-likelihood, never the penalized
        # objective the loop ascends (mirrors the early branch's res.loglik
        # reset after its loop).
        final_loglik <- if (exists("raw_loglik_update", inherits = FALSE) &&
                            is.finite(raw_loglik_update)) {
            raw_loglik_update
        } else if (is.finite(loglik_update)) {
            loglik_update
        } else {
            loglik
        }
        if (useY && is_binary_family(family) &&
            .flag_binary_outcome_separation(parallel_delta_coef(Gamma), "_LC[0-9]+$")) {
          warning("LUCID parallel model: at least one cluster's outcome ",
                  "coefficient is extreme (|log-odds| > 10), the classic ",
                  "signature of (quasi-)complete separation between ",
                  "cluster membership and Y -- likely at small N. The ",
                  "reported odds ratio and its bootstrap CI for that ",
                  "coefficient are not reliable point/interval estimates. ",
                  "Consider fewer clusters, more data, or a penalized ",
                  "outcome model.", call. = FALSE)
        }
        if (isTRUE(verbose)) {
            if (penalty_requested) {
                z_sel <- vapply(selectZ, function(x) {
                  if (is.null(dim(x))) sum(x) else sum(colSums(x) > 0)
                }, numeric(1))
                z_tot <- vapply(selectZ, function(x) {
                  if (is.null(dim(x))) length(x) else ncol(x)
                }, numeric(1))
                cat(sprintf("Finished LUCID parallel model: observed-data log-likelihood = %.3f; selected G = %d/%d; selected Z by layer = %s.\n\n",
                    final_loglik, sum(selectG), length(selectG), paste0(z_sel, "/", z_tot, collapse = ", ")))
            }
            else {
                cat(sprintf("Finished LUCID parallel model: log-likelihood = %.3f.\n\n", 
                    final_loglik))
            }
        }
        else {
            if (penalty_requested) {
                z_sel <- vapply(selectZ, function(x) {
                  if (is.null(dim(x))) sum(x) else sum(colSums(x) > 0)
                }, numeric(1))
                z_tot <- vapply(selectZ, function(x) {
                  if (is.null(dim(x))) length(x) else ncol(x)
                }, numeric(1))
                cat(sprintf("Finished LUCID parallel model. Selected G: %d/%d; Selected Z by layer: %s.\n", 
                    sum(selectG), length(selectG), paste0(z_sel, "/", z_tot, collapse = ", ")))
            }
            else {
                cat("Finished LUCID parallel model.\n")
            }
        }
        results <- list(res_Beta = res_Beta, res_Mu = Mu, res_Sigma = Sigma, 
            res_Gamma = res_Gamma, K = K, N = N, var.names = list(Gnames = Gnames, 
                Znames = Znames, Ynames = Ynames), init_omic.data.model = modelNames, 
            likelihood = final_loglik, inclusion.p = post.p, 
            family = family, select = list(selectG = selectG, 
                selectG_layer = selectG_layer, selectZ = selectZ), useY = useY, Z = Z, z = Estep_r, 
            init_impute = init_impute, init_par = init_par, Rho = list(Rho_G = Rho_G,
                Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov),
            outcome_penalty = outcome_penalty,
            Beta_ridge = Beta_ridge, outcome_method = outcome_method,
            missing_summary = .attach_imputation_quality(
                missing_summary, Z, lapply(na_pattern, `[[`, "index"), "parallel"),
            em_control = list(tol = tol, max_itr = max_itr, max_tot.itr = max_tot.itr,
                converged = em_converged, n_iter = em_iter,
                n_restart = n_restart, loglik_trace = loglik_trace,
                n_starts = 1L, n_starts_ok = 1L,
                warm_start = isTRUE(warm_ok) && n_restart == 0L,
                separation = separation))
        class(results) <- c("lucid_parallel")
        return(results)
    }
}
