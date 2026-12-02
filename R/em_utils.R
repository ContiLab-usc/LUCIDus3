# EM-machinery utilities shared by the fitting entry points: parameter
# initializers, log-likelihood/penalty math, and small array helpers.

#' Marginal cluster-inclusion probability for one omics layer
#'
#' Collapses the joint responsibility array down to one layer's marginal
#' probabilities, row by row.
#'
#' @param r Joint responsibility array (one dimension per layer, plus a
#'   trailing observation dimension).
#' @param N Number of observations.
#' @param layer Which layer's margin to extract.
#' @return An \code{N x K[layer]} matrix of marginal probabilities.
#' @noRd
compute_res_r <- function(r, N, layer) {
  r_margin <- t(sapply(1:N, function(j) {
    marginSums(lastInd(r,j), margin = layer)
  }))
  return(r_margin)
}


#' Observed-data log-likelihood from a joint log-likelihood array
#'
#' Sums \code{safe_log_sum_exp()} over the latent-state dimension(s) for
#' each observation.
#'
#' @param log_joint A joint log-likelihood array: a matrix (early model,
#'   observations as rows) or a multi-dimensional array (parallel model,
#'   observations as the last dimension).
#' @param observations "rows" (early) or "last" (parallel): which dimension
#'   indexes observations.
#' @return The scalar total observed-data log-likelihood.
#' @noRd
observed_loglik <- function(log_joint, observations = c("rows", "last")) {
  observations <- match.arg(observations)
  d <- dim(log_joint)
  if (is.null(d) || length(d) < 2L) {
    stop("log_joint must contain latent-state and observation dimensions")
  }

  if (observations == "rows") {
    if (length(d) != 2L) {
      stop("row-oriented log_joint must be a matrix")
    }
    return(sum(apply(log_joint, 1L, safe_log_sum_exp)))
  }

  n <- d[length(d)]
  sum(vapply(seq_len(n), function(i) {
    safe_log_sum_exp(as.numeric(lastInd(log_joint, i)))
  }, numeric(1)))
}

#' Observed-data log-likelihood for the parallel model
#'
#' Thin wrapper around \code{\link{observed_loglik}} for the parallel
#' model's observation-last array layout.
#'
#' @param Estep_array Joint log-likelihood array from \code{\link{Estep}}.
#' @param Estep_r Unused; accepted for a consistent call signature.
#' @return The scalar total observed-data log-likelihood.
#' @noRd
cal_loglik <- function(Estep_array, Estep_r = NULL) {
  observed_loglik(Estep_array, observations = "last")
}

#' Report a log-likelihood decrease, in the language of the current regime
#'
#' Whether a decrease is a problem depends on what the M-step guarantees.
#' Under a plain EM step the objective must not decrease, so any drop past
#' numerical tolerance is a genuine numerical problem. Under sporadic
#' missingness the I-step is a majorization, and under a penalty the
#' \eqn{\mu}-update is a single coordinate sweep (\code{est_mu()}) and
#' \eqn{\Sigma} comes from \code{glasso} with the covariance taken about the
#' PREVIOUS mean -- all approximate maximizers of the penalized objective. A
#' bounded dip there is expected behaviour of the algorithm as specified, not
#' a fault, and saying otherwise sends users hunting for a bug that is not
#' there.
#'
#' @param model_label "early" or "parallel", for the message.
#' @param itr Iteration number.
#' @param old,new The previous and current objective values.
#' @param approx \code{TRUE} when imputation or a penalty is active.
#' @return Invisibly \code{NULL}; called for its \code{warning()} side effect.
#' @noRd
warn_loglik_dip <- function(model_label, itr, old, new, approx, state = NULL) {
  # Once per fit, not once per iteration: a penalty strong enough to stall the
  # mu sweep dips on EVERY iteration, which used to bury the console in 500
  # identical warnings.  `state` is an environment the caller keeps across
  # iterations; the count is reported by warn_loglik_dip_summary().
  if (!is.null(state)) {
    state$n <- (if (is.null(state$n)) 0L else state$n) + 1L
    state$model_label <- model_label
    state$approx <- approx
    if (state$n > 1L) return(invisible(NULL))
  }
  if (approx) {
    warning(sprintf(
      paste0("LUCID %s model: the penalized objective decreased at iteration %d ",
             "(from %.6f to %.6f) by more than the tolerated slack. Small ",
             "decreases are expected here -- the imputation step is a ",
             "majorization and the penalized mean/covariance updates are ",
             "approximate maximizers -- but a decrease this large suggests the ",
             "penalty is too strong for these data or the covariance is ",
             "ill-conditioned. Inspect fit$em_control$loglik_trace."),
      model_label, itr, old, new), call. = FALSE)
  } else {
    warning(sprintf(
      paste0("LUCID %s model: log-likelihood decreased at iteration %d ",
             "(from %.6f to %.6f); this indicates a numerical problem, not ",
             "expected EM behaviour."),
      model_label, itr, old, new), call. = FALSE)
  }
  invisible(NULL)
}


#' Report how many log-likelihood dips a fit saw in total
#'
#' Called once after the EM loop. \code{warn_loglik_dip()} warns only about
#' the first dip, so without this a fit that dipped on every one of 500
#' iterations would look like it dipped once.
#'
#' @param state The environment passed to \code{warn_loglik_dip()}.
#' @return Invisibly \code{NULL}.
#' @noRd
warn_loglik_dip_summary <- function(state) {
  n <- if (is.null(state) || is.null(state$n)) 0L else state$n
  if (n > 1L) {
    warning(sprintf(
      paste0("LUCID %s model: the objective decreased on %d iterations in ",
             "total (only the first was reported above). The estimates are ",
             "returned, but treat them as unconverged."),
      state$model_label, n), call. = FALSE)
  }
  invisible(NULL)
}


#' L1 penalty of the parallel model's current parameters
#'
#' The parallel counterpart of \code{\link{early_penalty_value}}: summed over
#' layers, with the same conventions, so that both model types' EM loops ascend
#' the same kind of objective. In particular the covariance term penalizes the
#' PRECISION matrix, because that is what \code{glasso} penalizes -- the
#' now-removed accounting inside \code{Mstep_XtoZ()} penalized the covariance
#' instead, and was never read by anything.
#'
#' @param beta List of per-layer \eqn{G \to X} coefficient matrices.
#' @param mu,sigma Lists of per-layer cluster means and covariance arrays.
#' @param rho_g,rho_mu,rho_cov The three L1 penalties.
#' @param dim_g_exposure Number of exposure columns (covariates are not
#'   penalized, matching \code{penalty.factor} in the M-step).
#' @return The scalar total penalty, to be SUBTRACTED from the
#'   observed-data log-likelihood.
#' @noRd
parallel_penalty_value <- function(beta, mu, sigma, rho_g, rho_mu, rho_cov,
                                   dim_g_exposure) {
  total <- 0
  if (rho_g != 0 && length(beta)) {
    total <- total + rho_g * sum(vapply(beta, function(b) {
      if (is.null(b)) return(0)
      bm <- as.matrix(b)
      cols <- 1L + seq_len(min(dim_g_exposure, max(0L, ncol(bm) - 1L)))
      sum(abs(bm[, cols, drop = FALSE]))
    }, numeric(1)))
  }
  if (rho_mu != 0 && length(mu)) {
    total <- total + rho_mu * sum(vapply(mu, function(m) {
      if (is.null(m)) 0 else sum(abs(as.matrix(m)))
    }, numeric(1)))
  }
  if (rho_cov != 0 && length(sigma)) {
    total <- total + rho_cov * sum(vapply(sigma, function(sg) {
      if (is.null(sg)) return(0)
      sum(vapply(seq_len(dim(sg)[3]), function(k) {
        sum(abs(safe_solve(sg[, , k])))
      }, numeric(1)))
    }, numeric(1)))
  }
  total
}


#' Total penalty value for the early model's penalized log-likelihood
#'
#' Sums the L1 penalty on exposure coefficients (excluding covariates), the
#' L1 penalty on omics means, and the graphical-lasso penalty on omics
#' precision matrices -- so \code{penalized loglik = loglik - this}.
#'
#' @param beta,mu,sigma Current parameter estimates.
#' @param rho_g,rho_mu,rho_cov \code{Rho_G}, \code{Rho_Z_Mu}, \code{Rho_Z_Cov}.
#' @param dim_g_exposure Number of true exposure columns in \code{beta}
#'   (remaining columns are covariates, never penalized).
#' @return The scalar total penalty.
#' @noRd
early_penalty_value <- function(beta, mu, sigma, rho_g, rho_mu, rho_cov,
                                dim_g_exposure) {
  beta_penalty <- if (rho_g == 0) 0 else {
    rho_g * sum(abs(beta[, 1L + seq_len(dim_g_exposure), drop = FALSE]))
  }
  mu_penalty <- if (rho_mu == 0) 0 else rho_mu * sum(abs(mu))
  precision_penalty <- if (rho_cov == 0) 0 else {
    rho_cov * sum(vapply(seq_len(dim(sigma)[3]), function(k) {
      sum(abs(safe_solve(sigma[, , k])))
    }, numeric(1)))
  }
  beta_penalty + mu_penalty + precision_penalty
}

#' Log-sum-exp, as used by the parallel model's exposure E-step
#'
#' Equivalent to \code{safe_log_sum_exp()} but without its edge-case
#' handling for all-infinite input; kept as the separate implementation
#' \code{\link{f_GtoX}} already calls.
#'
#' @param vec A numeric vector.
#' @return The scalar log-sum-exp of \code{vec}.
#' @noRd
LogSumExp <- function(vec) {
  max_vec <- max(vec)
  trick <- max_vec + log(sum(exp(vec - max_vec)))
  return(trick)
}



#' Extract the n-th slice along an array's last dimension
#'
#' @param x An array.
#' @param n Index along the last dimension.
#' @return The n-th slice, as an array with one fewer dimension than
#'   \code{x}.
#' @noRd
lastInd <- function(x, n){
  d <- dim(x)
  d.new <- d[-length(d)]
  block.size <- prod(d.new)
  res <- x[(block.size * (n - 1) + 1):(block.size * n)]
  array(res, dim = d.new)
}



#' Validate a K (number-of-clusters) specification
#'
#' Every element of \code{K} must be a whole number >= 2 -- a single-cluster
#' model has no latent structure to estimate. Called from every fitting and
#' tuning entry point (\code{lucid()}, \code{est_lucid()}, \code{estimate_lucid()},
#' \code{tune_lucid_auxi()}) so a bad \code{K} is always reported at the call
#' the user actually made, not from deep inside the EM machinery.
#'
#' @param K Integer, or vector/list of integers for a "parallel"/"serial" model.
#' @return Invisibly \code{NULL}; called for its \code{stop()} side effect.
#' @noRd
check_K <- function(K) {
  for(x in K) {
    if(x != as.integer(x)) {
      stop("K should be a vector of integer")
    }
  }
  if(min(K) < 2) {
    stop("each element in K should be greater or equal than 2")
  }
}




#' Random initial cluster means, per layer (parallel model)
#'
#' @param K Per-layer cluster counts.
#' @param nZ Per-layer number of omics features.
#' @return A list, one \code{K[i] x nZ[i]} matrix per layer.
#' @noRd
initialize_Mu <- function(K, nZ) {
  nOmics <- length(K)
  Mu <- vector(mode = "list", length = nOmics)
  for(i in 1:nOmics) {
    # For parallel model: K clusters x M features
    Mu[[i]] <- matrix(runif(K[i] * nZ[i], min = -1, max = 1),
                      nrow = K[i],  # K clusters in rows
                      ncol = nZ[i]) # M features in columns
  }
  return(Mu)
}



#' Identity-matrix initial cluster covariances, per layer (parallel model)
#'
#' @param K Per-layer cluster counts.
#' @param nZ Per-layer number of omics features.
#' @return A list, one \code{nZ[i] x nZ[i] x K[i]} array of identity
#'   matrices per layer.
#' @noRd
initialize_Sigma <- function(K, nZ) {
  nOmics <- length(K)
  Sigma <- vector(mode = "list", length = nOmics)
  for(i in 1:nOmics) {
    # each element is an array of nZ[i] x nZ[i] x K[i]
    Sigma[[i]] <- array(0, dim = c(nZ[i], nZ[i], K[i]))
    for(j in 1:K[i]) {
      Sigma[[i]][, , j] <- diag(nZ[i])
    }
  }
  return(Sigma)
}





#' The sentinel meaning "choose a geometry the data can support"
#'
#' Kept as a constant so the early path, the parallel/serial path and the
#' argument validation cannot drift apart on its spelling.
#' @noRd
GEOM_AUTO <- "auto"


#' Candidate geometries that the data can actually support
#'
#' mclust's full model set, less any geometry whose covariance parameter count
#' exceeds what \code{n} rows can identify. The filter removes only the
#' unsupportable; BIC's own \code{npars * log(N)} penalty chooses among what
#' remains, so the bound is deliberately permissive (two rows per parameter).
#'
#' This is what makes automatic selection affordable. The geometries it drops
#' at high dimension are the full-covariance ones, which are simultaneously
#' the most expensive to fit and the ones that cannot be estimated -- at
#' d = 50, K = 2 the search falls from ~56 s (all 14) to ~0.03 s, and returns
#' the same model.
#'
#' @param d Number of features.
#' @param K Number of clusters.
#' @param n Number of rows available to estimate from.
#' @return A character vector of mclust model names, never empty.
#' @noRd
feasible_geometries <- function(d, K, n) {
  cand <- mclust.options("emModelNames")
  ok <- vapply(cand, function(m) {
    np <- try(nVarParams(m, d = d, G = K), silent = TRUE)
    if (inherits(np, "try-error") || !is.finite(np)) FALSE else np <= n / 2
  }, logical(1))
  keep <- cand[ok]
  # Never hand mclust an empty set: EII has d + 1 parameters at any K, so it
  # is the one geometry that is always estimable.
  if (!length(keep)) "EII" else keep
}


#' A hierarchical start that does not collapse at high dimension
#'
#' \code{Mclust()} seeds EM from model-based hierarchical agglomeration, and by
#' default agglomerates under \code{VVV} -- guarded only by
#' \code{if (n > d)}, which protects the strictly singular case and nothing
#' else. Well inside \code{n > d} (measured at n = 800, d = 75) that
#' agglomeration collapses onto a single component, leaving one cluster with
#' ~90\% of the rows before EM takes its first step; EM then merely polishes a
#' degenerate partition. Agglomerating under \code{EII} instead is stable at
#' any dimension and 2x (d = 8) to 22x (d = 100) cheaper.
#'
#' \code{mclust.options(hcModelName = )} cannot be used for this from package
#' code -- mclust's \code{.mclust} binding is locked unless the package is
#' attached, which a package must not do. Supplying \code{hcPairs} directly is
#' the stateless equivalent and gives identical results.
#'
#' Supplying \code{hcPairs} bypasses mclust's own row subsampling for large
#' \code{n} (\code{mclustBIC} subsamples only when \code{hcPairs} is absent),
#' so this function has to honour \code{mclust.options("subset")} itself and
#' return the subset alongside the pairs. Agglomeration is quadratic in
#' \code{n}: on the full data it measured 21 s at \code{n = 5000}, 216 s at
#' 10000 and 1462 s at 20000, against 1.4-1.9 s on the 2000-row subsample.
#'
#' @param Z A numeric matrix.
#' @param cache Optional environment memoising the result; the agglomeration
#'   depends only on the data, so restarts and \code{n_starts} must not pay
#'   for it twice.
#' @param key Cache key, typically the layer index.
#' @return An \code{hcPairs} object for \code{initialization = list(hcPairs = )}.
#' @noRd
robust_hc_pairs <- function(Z, cache = NULL, key = "1") {
  key <- paste0("hc", key)
  if (!is.null(cache) && !is.null(cache[[key]])) {
    return(cache[[key]])
  }
  # Agglomerative clustering is quadratic in n, which is why mclust caps it at
  # mclust.options("subset") rows and seeds EM from that subsample. Supplying
  # hcPairs bypasses that cap (mclustBIC only subsamples when hcPairs is
  # absent), so the cap has to be honoured here or large cohorts pay for it:
  # measured 21 s at n = 5000, 216 s at n = 10000 and 1462 s at n = 20000 on
  # the full data, against 1.4-1.9 s on the 2000-row subsample.
  n <- nrow(Z)
  cap <- suppressWarnings(as.integer(mclust.options("subset")))
  sub <- if (length(cap) == 1L && !is.na(cap) && cap > 0L && n > cap) {
    sample.int(n, cap)
  } else {
    NULL
  }
  dat <- if (is.null(sub)) Z else Z[sub, , drop = FALSE]
  pairs <- try(hc(data = dat, modelName = "EII",
                  use = mclust.options("hcUse")), silent = TRUE)
  # A refusal here is not fatal: mclust falls back to its own start when
  # hcPairs is NULL, which is the pre-existing behaviour.
  if (inherits(pairs, "try-error")) pairs <- NULL
  # `subset` must travel with the pairs: mclust indexes its m-step by it, and
  # pairs built on a subsample are meaningless against the full data.
  out <- list(hcPairs = pairs, subset = if (is.null(pairs)) NULL else sub)
  if (!is.null(cache)) cache[[key]] <- out
  out
}


#' Resolve one layer's geometry argument into mclust candidates
#'
#' @param spec One entry of the user's \code{init_omic.data.model}: a concrete
#'   mclust name, the \code{"auto"} sentinel, or \code{NA}/\code{NULL}.
#' @param d,K,n Layer dimension, cluster count and usable rows.
#' @return What to pass as \code{Mclust(modelNames = )}: a character vector, or
#'   \code{NULL} to let mclust try its full set unfiltered.
#' @noRd
geometry_candidates <- function(spec, d, K, n) {
  if (is.null(spec) || length(spec) == 0L || all(is.na(spec))) {
    return(NULL)
  }
  if (identical(as.character(spec), GEOM_AUTO)) {
    return(feasible_geometries(d = d, K = K, n = n))
  }
  as.character(spec)
}


#' Pick a geometry when there is no mclust fit to select from
#'
#' \code{init_par = "random"} has no BIC to consult, so \code{"auto"} cannot
#' mean "whatever BIC prefers". Keep the historical \code{EEV} when the data
#' can identify it, so a random start behaves as it always has, and otherwise
#' take the richest geometry that it can -- \code{mclust.options("emModelNames")}
#' runs simplest to richest, so that is the last feasible entry.
#'
#' @param spec The user's \code{init_omic.data.model} (one layer's worth).
#' @param d,K,n Dimension, cluster count and rows.
#' @param verbose Whether to report a substitution.
#' @return A single concrete mclust model name.
#' @noRd
resolve_geometry_without_fit <- function(spec, d, K, n, verbose = FALSE) {
  if (is.null(spec) || !length(spec) || all(is.na(spec))) {
    return("EEV")
  }
  if (!identical(as.character(spec), GEOM_AUTO)) {
    return(as.character(spec)[1])
  }
  feas <- feasible_geometries(d = d, K = K, n = n)
  pick <- if ("EEV" %in% feas) "EEV" else feas[length(feas)]
  if (verbose) {
    cat("Random initialization cannot BIC-select a geometry; using '", pick,
        "', the ", if (identical(pick, "EEV")) "default" else
        "richest geometry identifiable at these dimensions", "\n", sep = "")
  }
  pick
}


#' The geometry each serial stage actually fitted
#'
#' Each stage is its own early or parallel fit, so each has already resolved
#' its own geometry; collect those rather than echoing the caller's argument.
#' One entry per stage, unlisted so a chain of single-layer stages reads as a
#' plain character vector (matching early and parallel).
#'
#' @param submodel The fitted per-stage models.
#' @param fallback The caller's argument, used only if a stage recorded nothing.
#' @return A character vector of concrete mclust model names.
#' @noRd
.serial_resolved_geometry <- function(submodel, fallback = NULL) {
  got <- lapply(submodel, function(sm) sm$init_omic.data.model)
  got <- got[!vapply(got, is.null, logical(1))]
  if (!length(got)) {
    # Nothing to collect (e.g. every stage used a random start on an older
    # object); echo the argument rather than inventing a name.
    return(fallback)
  }
  out <- unlist(got, use.names = FALSE)
  if (GEOM_AUTO %in% out) {
    # A stage that still reports the sentinel resolved nothing; do not pass it
    # on as if it were a geometry.
    out <- out[out != GEOM_AUTO]
    if (!length(out)) return(fallback)
  }
  as.character(out)
}


#' Validate the user's init_omic.data.model argument
#'
#' Caught here rather than inside mclust, which reports an unknown geometry as
#' the opaque "mclust failed for specified model".
#'
#' @param x The user's \code{init_omic.data.model}.
#' @return \code{x}, invisibly, if it is a usable specification.
#' @noRd
validate_geometry_arg <- function(x) {
  if (is.null(x)) {
    return(invisible(x))
  }
  if (!is.character(x) || !length(x)) {
    stop("`init_omic.data.model` must be NULL, \"", GEOM_AUTO,
         "\", or one or more mclust model names; see ?mclust::mclustModelNames",
         call. = FALSE)
  }
  if (GEOM_AUTO %in% x) {
    # "auto" is a whole-model instruction, not a per-layer geometry: mixing it
    # into a vector would silently recycle it as if it were one.
    if (length(x) > 1L) {
      stop("`init_omic.data.model = \"", GEOM_AUTO,
           "\"` selects a geometry per layer on its own and cannot be combined ",
           "with other model names. Use \"", GEOM_AUTO,
           "\" alone, a single model name, or one name per layer.",
           call. = FALSE)
    }
    return(invisible(x))
  }
  known <- mclust.options("emModelNames")
  bad <- setdiff(x, known)
  if (length(bad)) {
    stop("unknown `init_omic.data.model`: ", paste0("\"", bad, "\"", collapse = ", "),
         ". Valid values are \"", GEOM_AUTO, "\", NULL, or any of: ",
         paste(known, collapse = ", "), ".", call. = FALSE)
  }
  invisible(x)
}


#' Model-based initial cluster means/covariances, per layer (parallel model)
#'
#' Runs \code{mclust::Mclust()} per layer (on rows with an observed value in
#' that layer) to get data-driven starting values, rather than the
#' random/identity initializers.
#'
#' @param K Per-layer cluster counts.
#' @param Z Omics data, one matrix per layer.
#' @param modelNames Per-layer geometry: a concrete \code{mclust} model name,
#'   the \code{"auto"} sentinel (BIC-select among the geometries this layer's
#'   \code{n} and \code{d} can identify), or \code{NULL} to let \code{mclust}
#'   search its full set unfiltered.
#' @param na_pattern Per-layer missingness info from \code{check_na()}.
#' @param hc_cache Optional environment memoising the hierarchical start across
#'   EM restarts; see \code{robust_hc_pairs()}.
#' @return A list: \code{Mu}, \code{Sigma} (per layer), \code{z} (initial
#'   responsibilities, expanded back to all \code{N} rows), and
#'   \code{modelNames} (the geometric model actually used per layer, needed
#'   downstream since the M-step cannot re-derive an auto-selected choice).
#' @noRd
initialize_Mu_Sigma <- function(K, Z, modelNames, na_pattern, hc_cache = NULL) {
  nOmics <- length(K)
  Mu <- vector(mode = "list", length = nOmics)
  Sigma <- vector(mode = "list", length = nOmics)
  z <- vector(mode = "list", length = nOmics)
  # The geometric model each layer ended up with. When `modelNames` is NULL or
  # "auto" the caller asked mclust to choose, and the choice has to be reported
  # back: the M-step calls mclust::mstep(), which needs a concrete model name
  # and cannot re-derive it. Mirrors the early path's `model.best`.
  resolved <- character(nOmics)
  for(i in 1:nOmics) {
    # Exclude all-missing rows for layer-specific GMM fit.
    idx_obs <- na_pattern[[i]]$indicator_na != 3
    Zi <- Z[[i]][idx_obs, , drop = FALSE]
    cand <- geometry_candidates(modelNames[i], d = ncol(Zi), K = K[i],
                                n = nrow(Zi))
    start <- robust_hc_pairs(Zi, cache = hc_cache, key = i)
    temp_fit <- Mclust(data = Zi,
                       G = K[i],
                       modelNames = cand,
                       initialization = list(hcPairs = start$hcPairs,
                                             subset = start$subset))
    if (is.null(temp_fit)) {
      stop("mclust failed for omics layer ", i,
           " - set init_omic.data.model to `NULL` to conduct automatic model selection")
    }
    resolved[i] <- temp_fit$modelName
    # Transpose mean matrix for parallel model - means should be K x M
    Mu[[i]] <- t(temp_fit$parameters$mean)  # Transpose to get K x M
    Sigma[[i]] <- temp_fit$parameters$variance$sigma
    # Expand initial responsibilities back to full N rows so downstream
    # multinomial regressions align with G.
    z_full <- matrix(1 / K[i], nrow = nrow(Z[[i]]), ncol = K[i])
    z_full[idx_obs, ] <- temp_fit$z
    z[[i]] <- z_full
  }
  return(list(Mu = Mu,
              Sigma = Sigma,
              z = z,
              modelNames = resolved))
}



#' Initial outcome parameter object from initial responsibilities (parallel model)
#'
#' @param K Per-layer cluster counts.
#' @param CoY Optional outcome covariates.
#' @param family "normal" or "binary".
#' @param z Per-layer initial responsibilities (from
#'   \code{\link{initialize_Mu_Sigma}}).
#' @param Y Outcome data.
#' @return A parallel-model outcome parameter object (see
#'   \code{\link{parallel_delta_from_coef}}).
#' @noRd
initialize_Delta <- function(K, CoY, family = c("normal", "binary"),
                             z, Y) {
  joint_r <- parallel_joint_from_marginals(z, K)
  fit_parallel_outcome(
    Y = Y, r = joint_r, K = K, N = nrow(z[[1]]),
    family = to_parallel_family(family), CoY = CoY
  )$Gamma
}




#' Expand a flat coefficient vector into a joint-state array
#'
#' @param K Per-layer cluster counts.
#' @param mu Flat coefficient vector: intercept followed by each layer's
#'   non-reference cluster effects.
#' @return A \code{K[1] x ... x K[nOmics]} array (see
#'   \code{\link{parallel_state_array}}).
#' @noRd
vec_to_array <- function(K, mu) {
  pos <- 2L
  effects <- lapply(K, function(k) {
    n <- k - 1L
    value <- c(0, if (n > 0L) mu[seq.int(pos, length.out = n)])
    pos <<- pos + n
    value
  })
  parallel_state_array(mu[1], effects, K)
}
