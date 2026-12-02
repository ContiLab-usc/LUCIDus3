# Internal outcome-model helpers.  Outcome parameters are stored in two forms:
# absolute cluster/state levels for likelihood calculations and reference-coded
# coefficients for reporting.

#' Detect a possible (quasi-)complete-separation binary-outcome fit
#'
#' A cluster-to-outcome coefficient whose magnitude implies an odds ratio no
#' real effect could plausibly produce is the classic signature of
#' (quasi-)complete separation between cluster membership and a binary Y --
#' expected to happen occasionally at small N, since LUCID's whole purpose is
#' finding clusters that associate with Y, and a small sample can let that
#' association become (quasi-)perfect for one cluster. The logistic MLE is
#' still finite in that regime, but numerically extreme and not a reliable
#' point/interval estimate.
#'
#' This checks coefficient magnitude directly rather than relying on
#' \code{glm()}'s own "did not converge" / "fitted probabilities numerically
#' 0 or 1" warnings: those are deviance- and exact-boundary-triggered
#' respectively, and empirically do NOT reliably fire under the soft,
#' continuous cluster-responsibility weights LUCID's outcome M-step uses,
#' even for coefficients this large (confirmed with the package's own
#' fitted-weight construction: \code{glm()} reported \code{converged = TRUE}
#' with no warning at a fitted coefficient of ~25 on a 20-observation,
#' completely-separating toy example).
#'
#' @param coef A named numeric vector of outcome coefficients (log-odds
#'   scale) -- typically \code{res_Gamma$beta} (early) or
#'   \code{parallel_delta_coef(Gamma)} (parallel).
#' @param name_pattern Regex selecting which names count as a cluster
#'   effect, as opposed to the intercept or a CoY covariate (which can
#'   legitimately have a large coefficient without indicating separation
#'   from cluster membership).
#' @param threshold Log-odds magnitude beyond which a coefficient is
#'   flagged. Default 10 (odds ratio ~22026) is chosen to be far beyond any
#'   plausible real cluster-outcome effect, while still catching the
#'   coefficients this checks for in practice (which are typically >> 10 in
#'   magnitude once separation occurs).
#' @return \code{TRUE} if any matching coefficient exceeds \code{threshold}
#'   in magnitude; \code{FALSE} if none do or \code{coef} is empty/unnamed.
#' @noRd
.flag_binary_outcome_separation <- function(coef, name_pattern, threshold = 10) {
  if (is.null(coef) || length(coef) == 0) return(FALSE)
  nm <- names(coef)
  if (is.null(nm)) return(FALSE)
  is_cluster <- grepl(name_pattern, nm)
  any(is_cluster & is.finite(coef) & abs(coef) > threshold)
}

#' Fit a weighted binary-outcome model: plain glm() or Firth-penalized
#'
#' Shared by \code{fit_early_outcome()} and \code{fit_parallel_outcome()} so
#' both model types dispatch on \code{outcome_penalty} identically.
#'
#' @param form A formula, \code{Y ~ <predictors>}.
#' @param data The (replicated per-cluster) data frame.
#' @param weights Cluster-responsibility weights, one per row of \code{data}.
#' @param outcome_penalty \code{"none"} or \code{"firth"}.
#' @return A fitted model object (\code{glm} or \code{logistf}); both
#'   support \code{stats::coef()}, which is all every caller needs.
#' @noRd
.fit_weighted_binary <- function(form, data, weights, outcome_penalty = "none") {
  # do.call(), not a direct glm()/logistf() call: both use model.frame()'s
  # NSE to resolve a `weights = weights` argument, which re-evaluates the
  # unevaluated symbol `weights` in the calling frame via match.call() --
  # and since THIS function's own formal parameter is also named `weights`,
  # a direct call intermittently resolves that symbol to the imported
  # `stats::weights` S3 generic (a closure) instead of this function's
  # local vector, raising "invalid type (closure) for variable '(weights)'".
  # Confirmed empirically: this exact call pattern is fine when glm() is
  # called directly inside fit_early_outcome()/fit_parallel_outcome() (both
  # of which also happen to name their own local weights vector `weights`),
  # but breaks once wrapped in an extra function call layer like this one.
  # do.call() sidesteps the NSE entirely by passing already-evaluated
  # arguments as a list.
  if (identical(outcome_penalty, "firth")) {
    if (!requireNamespace("logistf", quietly = TRUE)) {
      stop("outcome_penalty = 'firth' requires the 'logistf' package. ",
           "Install it with install.packages('logistf'), or use ",
           "outcome_penalty = 'none'.", call. = FALSE)
    }
    # pl = FALSE: skip logistf's profile-likelihood CI, which this M-step
    # (called every EM iteration) has no use for and which is far more
    # expensive than the point estimate alone; boot_lucid() is LUCIDus's own
    # bootstrap CI mechanism regardless of outcome_penalty.
    return(do.call(logistf::logistf, list(formula = form, data = data,
                                          weights = weights, pl = FALSE)))
  }
  suppressWarnings(do.call(stats::glm, list(
    formula = form, data = data, weights = weights,
    family = stats::binomial(), control = stats::glm.control(maxit = 100)
  )))
}

#' Build an early-model outcome parameter object from absolute cluster levels
#'
#' Converts absolute per-cluster outcome levels (used for likelihood
#' calculations) into the reference-coded \code{beta} representation (used
#' for reporting), and packages both together.
#'
#' @param cluster_effect Absolute outcome level for each cluster.
#' @param covariate Covariate coefficients, if any.
#' @param sigma Residual SD per cluster (normal outcome only).
#' @param covariate_names Names for \code{covariate}.
#' @return A list: \code{beta} (reference-coded), \code{cluster_effect},
#'   \code{covariate}, \code{sigma}, \code{parameterization}.
#' @noRd
early_gamma_from_levels <- function(cluster_effect, covariate = numeric(0),
                                    sigma = NULL, covariate_names = NULL) {
  K <- length(cluster_effect)
  coef <- c(cluster_effect[1], cluster_effect[-1] - cluster_effect[1], covariate)
  names(coef) <- c("(Intercept)", if (K > 1) paste0("LC", 2:K), covariate_names)
  list(
    beta = coef,
    cluster_effect = as.numeric(cluster_effect),
    covariate = as.numeric(covariate),
    sigma = sigma,
    parameterization = "absolute_cluster_effect_v1"
  )
}

#' Recover absolute per-cluster outcome levels from a gamma object
#'
#' @param gamma An early-model outcome parameter object (see
#'   \code{\link{early_gamma_from_levels}}).
#' @param K Number of clusters.
#' @return Numeric vector of length \code{K}.
#' @noRd
early_gamma_levels <- function(gamma, K) {
  if (!is.null(gamma$cluster_effect)) {
    return(as.numeric(gamma$cluster_effect))
  }
  beta <- as.numeric(gamma$beta)
  c(beta[1], beta[1] + beta[seq.int(2, K)])
}

#' Recover covariate coefficients from a gamma object
#'
#' @param gamma An early-model outcome parameter object.
#' @param K Number of clusters.
#' @return Numeric vector of covariate coefficients (possibly length zero).
#' @noRd
early_gamma_covariate <- function(gamma, K) {
  if (!is.null(gamma$covariate)) {
    return(as.numeric(gamma$covariate))
  }
  beta <- as.numeric(gamma$beta)
  if (length(beta) > K) beta[-seq_len(K)] else numeric(0)
}

#' M-step: outcome model for the early model
#'
#' Responsibility-weighted fit of \eqn{Y | X, CoY}. Without covariates and
#' for a normal outcome, this reduces to a closed-form weighted mean/SD; every
#' other case (binary outcome, or any covariates) is a weighted GLM/nonlinear
#' fit over cluster-indicator design. For a normal outcome with covariates,
#' cluster means AND cluster-specific residual SDs are estimated jointly by
#' direct maximization (heteroscedastic across clusters), since \code{lm()}
#' assumes one shared variance; the weighted least-squares fit is used as the
#' starting value and as a fallback if that maximization fails to converge.
#'
#' @param Y Outcome data.
#' @param r Current cluster responsibilities (N x K).
#' @param CoY Optional outcome covariates.
#' @param K Number of clusters.
#' @param CoYnames Column names for \code{CoY}.
#' @param family "normal" or "binary".
#' @param outcome_penalty For a binary outcome: \code{"none"} (default,
#'   plain \code{glm(family = binomial())}) or \code{"firth"} (Firth's
#'   penalized-likelihood logistic regression, via \code{logistf::logistf()}
#'   -- a Jeffreys-prior penalty that keeps the MLE finite under
#'   (quasi-)complete separation between cluster membership and Y, instead
#'   of the numerically extreme, poorly-identified coefficients plain
#'   \code{glm()} returns in that regime. Requires the \pkg{logistf}
#'   package. Ignored for a normal outcome.
#' @return An early-model outcome parameter object (see
#'   \code{\link{early_gamma_from_levels}}), with a \code{fit} element
#'   holding the underlying model object where one was fit.
#' @noRd
fit_early_outcome <- function(Y, r, CoY, K, CoYnames, family,
                              outcome_penalty = "none") {
  Y <- as.numeric(Y)
  r <- as.matrix(r)
  cov_names <- if (is.null(CoY)) character(0) else CoYnames

  if (is.null(CoY) && is_normal_family(family)) {
    levels <- colSums(r * Y) / colSums(r)
    sigma <- sqrt(colSums(r * vapply(levels, function(x) (Y - x)^2,
                                     numeric(length(Y)))) / colSums(r))
    return(early_gamma_from_levels(levels, sigma = sigma))
  }

  N <- length(Y)
  state <- factor(rep(seq_len(K), times = N), levels = seq_len(K))
  dat <- data.frame(Y = rep(Y, each = K), state = state)
  if (!is.null(CoY)) {
    CoY <- as.data.frame(CoY, check.names = FALSE)
    colnames(CoY) <- cov_names
    dat <- cbind(dat, CoY[rep(seq_len(N), each = K), , drop = FALSE])
  }
  weights <- as.vector(t(r))
  form <- stats::reformulate(c("state", cov_names), response = "Y")

  if (is_binary_family(family)) {
    # .fit_weighted_binary() picks plain glm() (maxit = 100, matching
    # fit_parallel_outcome()'s own call so the two model types hit the same
    # iteration budget under separation) or, if requested, Firth's
    # penalized-likelihood fit.
    fit <- .fit_weighted_binary(form, dat, weights, outcome_penalty)
    coef <- stats::coef(fit)
    if (anyNA(coef)) stop("Outcome model is not identifiable for the fitted latent clusters")
    names(coef) <- c("(Intercept)", paste0("LC", seq.int(2, K)), cov_names)
    levels <- c(coef[1], coef[1] + coef[seq.int(2, K)])
    covariate <- if (length(coef) > K) coef[-seq_len(K)] else numeric(0)
    sigma <- NULL
  } else {
    design <- stats::model.matrix(form, dat)
    fit0 <- stats::lm.wfit(design, dat$Y, w = weights)
    start_beta <- fit0$coefficients
    start_beta[!is.finite(start_beta)] <- 0
    start_resid <- dat$Y - as.numeric(design %*% start_beta)
    start_sigma <- vapply(seq_len(K), function(k) {
      idx <- dat$state == k
      sqrt(max(sum(weights[idx] * start_resid[idx]^2) / sum(weights[idx]), 1e-8))
    }, numeric(1))
    objective <- function(par) {
      beta <- par[seq_len(ncol(design))]
      sigma <- exp(par[ncol(design) + seq_len(K)])
      eta <- as.numeric(design %*% beta)
      -sum(weights * stats::dnorm(dat$Y, eta, sigma[as.integer(dat$state)], log = TRUE))
    }
    opt <- stats::nlminb(c(start_beta, log(start_sigma)), objective,
                         control = list(eval.max = 1000, iter.max = 1000,
                                        rel.tol = 1e-10))
    # D10: a nonzero nlminb code is not a reason to abort the whole EM fit.
    # Fall back to the weighted least-squares start, which is always defined,
    # and only fail if that is degenerate too.
    if (opt$convergence != 0 || !all(is.finite(opt$par))) {
      fallback <- c(start_beta, log(start_sigma))
      if (!all(is.finite(fallback)) || !is.finite(objective(fallback))) {
        stop("Outcome model is not identifiable for the fitted latent clusters")
      }
      warning("Weighted heteroscedastic outcome model did not converge; ",
              "using the weighted least-squares solution for this M-step.",
              call. = FALSE)
      opt <- list(par = fallback, objective = objective(fallback),
                  convergence = opt$convergence)
    }
    coef <- opt$par[seq_len(ncol(design))]
    names(coef) <- c("(Intercept)", paste0("LC", seq.int(2, K)), cov_names)
    levels <- c(coef[1], coef[1] + coef[seq.int(2, K)])
    covariate <- if (length(coef) > K) coef[-seq_len(K)] else numeric(0)
    sigma <- exp(opt$par[ncol(design) + seq_len(K)])
    fit <- list(coefficients = coef, sigma = sigma, objective = opt$objective,
                convergence = opt$convergence)
    class(fit) <- "lucid_weighted_gaussian"
  }
  out <- early_gamma_from_levels(levels, covariate, sigma, cov_names)
  out$fit <- fit
  out
}

#' Deterministic cluster ordering for an unsupervised (upstream serial) stage
#'
#' Upstream stages of a serial model have no outcome to order clusters by,
#' so their numbering was previously whatever the EM happened to land on --
#' seed-dependent, which made the reported delta coefficients (and their
#' signs) irreproducible across runs on identical data. Ordering
#' lexicographically by the cluster means of the omics block is deterministic,
#' data-driven, and independent of the outcome, which keeps the stage
#' genuinely unsupervised. Since 3.3.1 it is the tie-breaker of
#' \code{size_order_index()}, the primary rule for every stage fitted without
#' the outcome.
#'
#' @param mu Cluster means (K x Q matrix).
#' @return A permutation of \code{seq_len(nrow(mu))} giving the new cluster
#'   order.
#' @noRd
omics_order_index <- function(mu) {
  mu <- as.matrix(mu)
  do.call(order, c(as.data.frame(mu), list(seq_len(nrow(mu)))))
}

#' Match a replicate fit's clusters to a reference fit's clusters
#'
#' A bootstrap replicate is an independent refit, so its cluster 1..K need not
#' correspond to the reference (point-estimate) fit's cluster 1..K -- each fit
#' applies its own canonical relabel, and when that relabel's ordering statistic
#' is weak the labels flip between replicates. Stacking coefficient vectors by
#' name/position then mixes cluster 1's and cluster 2's replicates together and
#' inflates (or makes bimodal) the bootstrap interval. This finds the cluster
#' permutation that best lines the replicate up with the reference, using the
#' overlap of their per-subject posterior probabilities on the SAME rows.
#'
#' @param P_ref,P_rep Two \code{n x K} responsibility (posterior cluster
#'   probability) matrices for the identical set of rows, in the identical row
#'   order. \code{P_ref} is the reference fit restricted to the replicate's
#'   resampled subjects (\code{model$inclusion.p[indices, ]}); \code{P_rep} is
#'   the replicate fit's own \code{inclusion.p}.
#' @return An integer permutation \code{perm} of \code{seq_len(K)} such that
#'   replicate cluster \code{perm[k]} corresponds to reference cluster \code{k}
#'   -- i.e. reorder the replicate's parameters by \code{perm}. Returns the
#'   identity when the inputs are degenerate (\code{NULL}, wrong shape, all-NA).
#' @noRd
match_boot_clusters <- function(P_ref, P_rep) {
  if (is.null(P_ref) || is.null(P_rep)) return(NULL)
  P_ref <- as.matrix(P_ref)
  P_rep <- as.matrix(P_rep)
  K <- ncol(P_ref)
  if (K < 2L || ncol(P_rep) != K || nrow(P_ref) != nrow(P_rep)) {
    return(seq_len(max(K, ncol(P_rep))))
  }
  P_ref[!is.finite(P_ref)] <- 0
  P_rep[!is.finite(P_rep)] <- 0
  # overlap[i, j] = mass shared by reference cluster i and replicate cluster j
  overlap <- crossprod(P_ref, P_rep)
  if (K <= 6L) {
    perms <- .perm_all(K)
    scores <- vapply(perms, function(p) sum(overlap[cbind(seq_len(K), p)]), numeric(1))
    return(perms[[which.max(scores)]])
  }
  # greedy fallback for large K: repeatedly take the best remaining (i, j) pair
  perm <- integer(K)
  free_rep <- rep(TRUE, K)
  ord <- order(overlap, decreasing = TRUE)
  for (flat in ord) {
    i <- ((flat - 1L) %% K) + 1L
    j <- ((flat - 1L) %/% K) + 1L
    if (perm[i] == 0L && free_rep[j]) {
      perm[i] <- j
      free_rep[j] <- FALSE
    }
    if (all(perm != 0L)) break
  }
  if (any(perm == 0L)) perm[perm == 0L] <- which(free_rep)
  perm
}

#' All permutations of \code{1:n} (small n only), as a list of integer vectors
#' @noRd
.perm_all <- function(n) {
  if (n == 1L) return(list(1L))
  sub <- .perm_all(n - 1L)
  out <- vector("list", 0L)
  for (p in sub) {
    for (pos in seq_len(n)) {
      out[[length(out) + 1L]] <- append(p, n, after = pos - 1L)
    }
  }
  out
}

#' Relabel early-model cluster parameters into a canonical order
#'
#' Reorders clusters (by outcome level, or by the supplied \code{index}),
#' re-centering \code{beta} and \code{gamma} on the new reference cluster.
#'
#' @param beta,mu,sigma,gamma Current parameter estimates.
#' @param K Number of clusters.
#' @param index Optional explicit cluster permutation; if \code{NULL},
#'   ordered by outcome level (ascending).
#' @return A list: \code{beta}, \code{mu}, \code{sigma}, \code{gamma}
#'   (all reordered/re-centered), and \code{index} (the permutation used).
#' @noRd
relabel_early_parameters <- function(beta, mu, sigma, gamma, K, index = NULL) {
  levels <- early_gamma_levels(gamma, K)
  if (is.null(index)) index <- order(levels, seq_len(K))
  beta <- t(t(beta) - beta[index[1], ])[index, , drop = FALSE]
  mu <- mu[index, , drop = FALSE]

  sigma_array <- if (is.list(sigma)) {
    simplify2array(sigma)
  } else {
    sigma
  }
  sigma_array <- sigma_array[, , index, drop = FALSE]
  sigma_out <- lapply(seq_len(K), function(i) sigma_array[, , i, drop = FALSE][, , 1])

  covariate <- early_gamma_covariate(gamma, K)
  cov_names <- names(gamma$beta)
  cov_names <- if (length(covariate)) tail(cov_names, length(covariate)) else character(0)
  gamma_out <- early_gamma_from_levels(levels[index], covariate,
                                       if (is.null(gamma$sigma)) NULL else gamma$sigma[index],
                                       cov_names)
  list(beta = beta, mu = mu, sigma = sigma_out, gamma = gamma_out, index = index)
}

#' Reconstruct the joint cluster-state array from per-layer marginals
#'
#' @param z List of per-layer marginal cluster probabilities (each N x K_i).
#' @param K Per-layer cluster counts.
#' @return A \code{K[1] x ... x K[nOmics] x N} array of joint probabilities
#'   under a conditional-independence assumption across layers given the
#'   observation.
#' @noRd
parallel_joint_from_marginals <- function(z, K) {
  N <- nrow(z[[1]])
  grid <- expand.grid(lapply(K, seq_len), KEEP.OUT.ATTRS = FALSE)
  out <- matrix(0, nrow = prod(K), ncol = N)
  for (n in seq_len(N)) {
    probability <- rep(1, nrow(grid))
    for (i in seq_along(K)) probability <- probability * z[[i]][n, grid[[i]]]
    out[, n] <- probability
  }
  array(out, dim = c(K, N))
}

#' Build a parallel-model outcome parameter object from a coefficient vector
#'
#' Expands a flat coefficient vector (intercept, per-layer non-reference
#' cluster effects, covariates) into the full joint-state linear predictor
#' array, packaging both the additive per-layer effects and the resulting
#' state-level means/probabilities.
#'
#' @param coef Flat coefficient vector.
#' @param K Per-layer cluster counts.
#' @param family "normal" or "binary".
#' @param sd Residual SD (normal outcome only).
#' @param covariate_names Names for the covariate coefficients within
#'   \code{coef}.
#' @param fit Optional underlying model object to carry through.
#' @return A list: \code{mu} (state means/probabilities), \code{eta} (linear
#'   predictor), \code{intercept}, \code{effects} (per-layer, cluster-1
#'   fixed at zero), \code{covariate}, \code{coef}, \code{sd}, \code{K},
#'   \code{family}, \code{fit}, \code{parameterization}.
#' @noRd
parallel_delta_from_coef <- function(coef, K, family, sd = NULL,
                                     covariate_names = character(0), fit = NULL) {
  n_latent <- sum(K - 1)
  expected <- 1 + n_latent + length(covariate_names)
  coef_full <- numeric(expected)
  coef_full[seq_len(min(length(coef), expected))] <- as.numeric(coef)[seq_len(min(length(coef), expected))]
  names(coef_full) <- c("(Intercept)",
                        unlist(lapply(seq_along(K), function(i) paste0("Layer", i, "_LC", seq.int(2, K[i])))),
                        covariate_names)

  pos <- 2L
  effects <- lapply(seq_along(K), function(i) {
    n_i <- K[i] - 1L
    value <- c(0, if (n_i > 0) coef_full[seq.int(pos, length.out = n_i)])
    pos <<- pos + n_i
    as.numeric(value)
  })
  covariate <- if (length(covariate_names)) tail(coef_full, length(covariate_names)) else numeric(0)
  state_eta <- parallel_state_array(coef_full[1], effects, K)
  if (!is.null(fit)) fit$coefficients <- coef_full
  list(mu = if (to_parallel_family(family) == "binomial") stats::plogis(state_eta) else state_eta,
       eta = state_eta, intercept = unname(coef_full[1]), effects = effects,
       covariate = as.numeric(covariate), coef = coef_full, sd = sd, K = K,
       family = to_parallel_family(family), fit = fit,
       parameterization = "additive_state_effect_v1")
}

#' Build the joint-state linear predictor array from additive per-layer effects
#'
#' @param intercept Scalar intercept.
#' @param effects Per-layer additive cluster effects (cluster 1 fixed at zero).
#' @param K Per-layer cluster counts.
#' @return A \code{K[1] x ... x K[nOmics]} array.
#' @noRd
parallel_state_array <- function(intercept, effects, K) {
  grid <- expand.grid(lapply(K, seq_len), KEEP.OUT.ATTRS = FALSE)
  eta <- rep(intercept, nrow(grid))
  for (i in seq_along(K)) eta <- eta + effects[[i]][grid[[i]]]
  array(eta, dim = K)
}

#' Recover the flat coefficient vector from a parallel-model outcome object
#'
#' @param Delta A parallel-model outcome parameter object (see
#'   \code{\link{parallel_delta_from_coef}}).
#' @return Numeric coefficient vector, from whichever of \code{Delta$coef},
#'   \code{Delta$fit}, or \code{Delta$mu} is available.
#' @noRd
parallel_delta_coef <- function(Delta) {
  if (!is.null(Delta$coef)) return(Delta$coef)
  if (!is.null(Delta$fit)) return(stats::coef(Delta$fit))
  as.numeric(Delta$mu)
}

#' M-step: outcome model for the parallel model
#'
#' Responsibility-weighted GLM fit of \eqn{Y} on the joint cluster-state
#' indicator design (plus covariates). Falls back to an intercept-only fit if
#' the full design is not identifiable.
#'
#' @param Y Outcome data.
#' @param r Current joint-state responsibilities.
#' @param K Per-layer cluster counts.
#' @param N Number of observations.
#' @param family "normal" or "binary".
#' @param CoY Optional outcome covariates.
#' @param outcome_penalty For a binary outcome: \code{"none"} or
#'   \code{"firth"} (see \code{\link{fit_early_outcome}}). Ignored for a
#'   normal outcome.
#' @return A list: \code{fit} (the underlying model object) and \code{Gamma}
#'   (a parallel-model outcome parameter object).
#' @noRd
fit_parallel_outcome <- function(Y, r, K, N, family, CoY, outcome_penalty = "none") {
  family <- to_parallel_family(family)
  state_grid <- expand.grid(lapply(K, seq_len), KEEP.OUT.ATTRS = FALSE)
  state_design <- do.call(cbind, lapply(seq_along(K), function(i) {
    if (K[i] == 1L) return(NULL)
    out <- vapply(seq.int(2, K[i]), function(k) as.numeric(state_grid[[i]] == k),
                  numeric(nrow(state_grid)))
    if (is.null(dim(out))) out <- matrix(out, ncol = 1L)
    colnames(out) <- paste0("Layer", i, "_LC", seq.int(2, K[i]))
    out
  }))
  if (is.null(state_design)) state_design <- matrix(numeric(0), nrow(state_grid), 0L)
  design <- as.data.frame(state_design[rep(seq_len(nrow(state_grid)), times = N), , drop = FALSE],
                          check.names = FALSE)
  cov_names <- character(0)
  if (!is.null(CoY)) {
    CoY <- as.data.frame(CoY, check.names = FALSE)
    cov_names <- colnames(CoY)
    if (is.null(cov_names)) cov_names <- paste0("CoY", seq_len(ncol(CoY)))
    colnames(CoY) <- cov_names
    design <- cbind(design, CoY[rep(seq_len(N), each = nrow(state_grid)), , drop = FALSE])
  }
  dat <- cbind(data.frame(Y = rep(as.numeric(Y), each = nrow(state_grid))), design)
  weights <- as.vector(matrix(r, nrow = prod(K), ncol = N))
  form <- stats::reformulate(colnames(design), response = "Y")
  fit <- if (family == "binomial") {
    try(.fit_weighted_binary(form, dat, weights, outcome_penalty), silent = TRUE)
  } else {
    try(stats::lm(form, data = dat, weights = weights), silent = TRUE)
  }
  if (inherits(fit, "try-error")) {
    fit <- if (family == "binomial") {
      .fit_weighted_binary(stats::reformulate("1", response = "Y"), dat,
                           weights, outcome_penalty)
    } else {
      stats::lm(Y ~ 1, data = dat, weights = weights)
    }
  }
  coef <- stats::coef(fit)
  coef[is.na(coef)] <- 0
  sd <- if (family == "gaussian") {
    sqrt(sum(weights * stats::residuals(fit)^2) / sum(weights))
  } else NULL
  Delta <- parallel_delta_from_coef(coef, K, family, sd, cov_names, fit)
  list(fit = Delta$fit, Gamma = Delta)
}

#' Linear predictor for every observation and joint cluster state
#'
#' @param Delta A parallel-model outcome parameter object.
#' @param CoY Optional outcome covariates.
#' @param N Number of observations (inferred from \code{CoY} if omitted).
#' @return A \code{K[1] x ... x K[nOmics] x N} array of linear predictors.
#' @noRd
parallel_state_eta <- function(Delta, CoY = NULL, N = NULL) {
  eta0 <- if (!is.null(Delta$eta)) Delta$eta else {
    coef <- parallel_delta_coef(Delta)
    parallel_delta_from_coef(coef, Delta$K,
                             if (is.null(Delta$family)) "gaussian" else Delta$family)$eta
  }
  if (is.null(N)) N <- if (is.null(CoY)) 1L else nrow(CoY)
  out <- array(rep(as.numeric(eta0), N), dim = c(Delta$K, N))
  covariate <- if (!is.null(Delta$covariate)) Delta$covariate else numeric(0)
  if (!is.null(CoY) && length(covariate)) {
    shift <- as.numeric(as.matrix(CoY) %*% covariate)
    out <- sweep(out, length(Delta$K) + 1L, shift, "+")
  }
  out
}

#' Apply a per-layer cluster permutation to a joint-state array
#'
#' @param x An array with one dimension per layer (and, if
#'   \code{include_observation}, a trailing observation dimension).
#' @param permutations Per-layer cluster permutations.
#' @param include_observation Whether \code{x} has a trailing observation
#'   dimension left untouched by the permutation.
#' @return \code{x} with each layer's dimension reordered by its permutation.
#' @noRd
permute_parallel_array <- function(x, permutations, include_observation = FALSE) {
  indices <- lapply(permutations, identity)
  if (include_observation) indices <- c(indices, list(seq_len(dim(x)[length(permutations) + 1L])))
  do.call(`[`, c(list(x), indices, list(drop = FALSE)))
}

#' Relabel parallel-model cluster parameters into a canonical order
#'
#' Reorders each layer's clusters (by outcome effect, or by the supplied
#' \code{permutations}), re-centering \code{Beta} and \code{Delta} on the
#' new per-layer reference clusters.
#'
#' @param Beta,Mu,Sigma Current per-layer parameter estimates.
#' @param Delta Current outcome parameter object.
#' @param r Current joint-state responsibilities.
#' @param K Per-layer cluster counts.
#' @param selectZ Optional per-layer omics-selection indicators to permute
#'   alongside the parameters.
#' @param permutations Optional explicit per-layer permutations; if
#'   \code{NULL}, ordered by outcome effect (ascending) within each layer.
#' @return A list: \code{Beta}, \code{Mu}, \code{Sigma}, \code{Delta},
#'   \code{r} (all reordered/re-centered), \code{selectZ}, and
#'   \code{permutations} (the permutation used).
#' @noRd
relabel_parallel_parameters <- function(Beta, Mu, Sigma, Delta, r, K,
                                        selectZ = NULL, permutations = NULL) {
  if (is.null(permutations)) {
    permutations <- lapply(Delta$effects, function(x) order(x, seq_along(x)))
  }
  ref_effect <- vapply(seq_along(K), function(i) Delta$effects[[i]][permutations[[i]][1]], numeric(1))
  effects <- lapply(seq_along(K), function(i) {
    x <- Delta$effects[[i]][permutations[[i]]]
    x - x[1]
  })
  coef <- c(Delta$intercept + sum(ref_effect),
            unlist(lapply(effects, function(x) x[-1])), Delta$covariate)
  cov_names <- if (length(Delta$covariate)) tail(names(Delta$coef), length(Delta$covariate)) else character(0)
  Delta_new <- parallel_delta_from_coef(coef, K, Delta$family, Delta$sd, cov_names, Delta$fit)

  for (i in seq_along(K)) {
    full_beta <- rbind(0, Beta[[i]])
    full_beta <- t(t(full_beta) - full_beta[permutations[[i]][1], ])
    Beta[[i]] <- full_beta[permutations[[i]][-1], , drop = FALSE]
    Mu[[i]] <- Mu[[i]][permutations[[i]], , drop = FALSE]
    Sigma[[i]] <- Sigma[[i]][, , permutations[[i]], drop = FALSE]
    if (!is.null(selectZ) && !is.null(dim(selectZ[[i]])) && nrow(selectZ[[i]]) == K[i]) {
      selectZ[[i]] <- selectZ[[i]][permutations[[i]], , drop = FALSE]
    }
  }
  r <- permute_parallel_array(r, permutations, include_observation = TRUE)
  list(Beta = Beta, Mu = Mu, Sigma = Sigma, Delta = Delta_new, r = r,
       selectZ = selectZ, permutations = permutations)
}

# -----------------------------------------------------------------------------
# Added in 3.2.2/3.3.1: label ordering for unsupervised stages, probability-scale
# outcome model for useY = FALSE, ridge penalty value, separation diagnostics.
# -----------------------------------------------------------------------------

#' Deterministic cluster ordering by expected cluster size
#'
#' Used to label a stage fitted without the outcome (an upstream serial stage,
#' or any fit with \code{useY = FALSE}). Cluster 1 is the cluster with the
#' largest expected size \eqn{\sum_i r_{ik}}, cluster 2 the next largest, and
#' so on. Near-ties are broken by \code{\link{omics_order_index}} on the
#' cluster means, so the order is fully deterministic. Unlike ordering by the
#' mean of the first omics feature, the size ordering does not depend on which
#' feature happens to come first, so independent refits (e.g. bootstrap
#' replicates) land on the same labels far more often.
#'
#' @param r An \code{N x K} matrix of posterior cluster probabilities.
#' @param mu The \code{K x Q} cluster means (tie-breaker).
#' @return A permutation of \code{seq_len(K)}.
#' @noRd
size_order_index <- function(r, mu) {
  r <- as.matrix(r)
  size <- colSums(r, na.rm = TRUE)
  tie <- omics_order_index(mu)
  tie_rank <- integer(length(size))
  tie_rank[tie] <- seq_along(tie)
  order(-round(size, 6), tie_rank)
}

#' Outcome model on the posterior cluster probabilities (useY = FALSE)
#'
#' When the clusters are estimated without the outcome, the outcome model is a
#' second-step regression of Y on each subject's non-reference posterior
#' probabilities (plus \code{CoY}). This regression-calibration estimator
#' recovers the cluster contrast when the posterior probabilities are the
#' conditional membership probabilities, whereas a responsibility-weighted
#' regression over cluster states (LUCIDus 3.2.0-3.2.1 behaviour for
#' \code{useY = FALSE}) is attenuated towards zero by misclassification. It is
#' the estimator LUCIDus 3.1.0 used for \code{useY = FALSE}.
#'
#' @param Y Outcome (N-vector or N x 1 matrix).
#' @param p List of per-layer \code{N x K_l} posterior probability matrices
#'   (parallel), or a single matrix (early).
#' @param CoY Optional outcome covariates.
#' @param family "normal"/"gaussian" or "binary"/"binomial".
#' @param outcome_penalty "none" or "firth" (binary outcome only; Firth's
#'   penalized logistic regression via \pkg{logistf}).
#' @return A list: \code{coef} (named "(Intercept)", "LC1", "LC2", ...,
#'   covariates -- one "LC" term per non-reference probability column, in
#'   layer order, as in LUCIDus 3.1.0), \code{sd} (residual SD, normal only),
#'   \code{fit} (the \code{lm}/\code{glm} object) and \code{cov_names}.
#' @noRd
fit_pip_outcome <- function(Y, p, CoY = NULL, family, outcome_penalty = "none") {
  if (!is.list(p)) p <- list(p)
  pip <- do.call(cbind, lapply(p, function(x) {
    x <- as.matrix(x)
    x[, -1, drop = FALSE]
  }))
  colnames(pip) <- paste0("LC", seq_len(ncol(pip)))
  dat <- data.frame(Y = as.numeric(Y), pip, check.names = FALSE)
  cov_names <- character(0)
  if (!is.null(CoY)) {
    CoY <- as.data.frame(as.matrix(CoY), check.names = FALSE)
    cov_names <- colnames(CoY)
    if (is.null(cov_names)) cov_names <- paste0("CoY", seq_len(ncol(CoY)))
    colnames(CoY) <- cov_names
    dat <- cbind(dat, CoY)
  }
  form <- stats::reformulate(paste0("`", c(colnames(pip), cov_names), "`"),
                             response = "Y")
  binary <- to_parallel_family(family) == "binomial"
  fit <- if (binary) {
    .fit_weighted_binary(form, dat, rep(1, nrow(dat)),
                         outcome_penalty = outcome_penalty)
  } else {
    stats::lm(form, data = dat)
  }
  coef <- stats::coef(fit)
  coef[is.na(coef)] <- 0
  names(coef) <- c("(Intercept)", colnames(pip), cov_names)
  res <- stats::residuals(fit)
  sd <- if (binary) NULL else sqrt(sum(res^2) / length(res))
  list(coef = coef, sd = sd, fit = fit, cov_names = cov_names)
}

#' Probability-regression outcome model packed as a parallel-model Delta
#'
#' @param Y,CoY,family As in \code{\link{fit_pip_outcome}}.
#' @param post_p List of per-layer posterior probability matrices.
#' @param K Per-layer cluster counts.
#' @return The same \code{list(fit, Gamma)} shape as
#'   \code{fit_parallel_outcome()}. \code{Gamma$coef} carries the
#'   "Layer<l>_LC<k>" names used by the rest of the package;
#'   \code{fit$coefficients} keeps the LUCIDus 3.1.0 "LC1".."LCm" names, so
#'   code written against 3.1.0 that reads \code{res_Gamma$fit$coefficients}
#'   keeps working.
#' @noRd
fit_parallel_outcome_pip <- function(Y, post_p, K, family, CoY = NULL,
                                     outcome_penalty = "none") {
  pf <- fit_pip_outcome(Y, post_p, CoY = CoY, family = family,
                        outcome_penalty = outcome_penalty)
  fit <- list(coefficients = pf$coef, model = pf$fit, method = "pip")
  class(fit) <- "lucid_pip_outcome"
  Delta <- parallel_delta_from_coef(unname(pf$coef), K, family, sd = pf$sd,
                                    covariate_names = pf$cov_names, fit = NULL)
  Delta$fit <- fit
  Delta$outcome_method <- "pip"
  list(fit = fit, Gamma = Delta)
}

#' Probability-regression outcome model packed as an early-model gamma
#'
#' @param Y,CoY,family As in \code{\link{fit_pip_outcome}}.
#' @param r The \code{N x K} posterior probability matrix.
#' @param K Number of clusters.
#' @param CoYnames Names for \code{CoY}.
#' @return An early-model outcome object (see
#'   \code{\link{early_gamma_from_levels}}) with the usual "(Intercept)",
#'   "LC2".."LCK" names; \code{sigma} is the shared residual SD repeated per
#'   cluster (normal outcome).
#' @noRd
fit_early_outcome_pip <- function(Y, r, CoY, K, CoYnames, family,
                                  outcome_penalty = "none") {
  if (!is.null(CoY)) {
    CoY <- as.matrix(CoY)
    if (!is.null(CoYnames)) colnames(CoY) <- CoYnames
  }
  pf <- fit_pip_outcome(Y, list(r), CoY = CoY, family = family,
                        outcome_penalty = outcome_penalty)
  coef <- pf$coef
  levels <- c(coef[1], coef[1] + coef[seq.int(2, K)])
  covariate <- if (length(coef) > K) coef[-seq_len(K)] else numeric(0)
  sigma <- if (is.null(pf$sd)) NULL else rep(pf$sd, K)
  out <- early_gamma_from_levels(as.numeric(levels), as.numeric(covariate),
                                 sigma, pf$cov_names)
  out$fit <- pf$fit
  out$outcome_method <- "pip"
  out
}

#' Ridge (weight-decay) penalty value, matching nnet::multinom's objective
#'
#' @param beta A coefficient matrix or a list of them.
#' @param decay The \code{Beta_ridge} value.
#' @return \code{decay * sum(beta^2)} (0 when \code{decay == 0}).
#' @noRd
ridge_penalty_value <- function(beta, decay) {
  if (is.null(decay) || decay == 0) return(0)
  b <- if (is.list(beta)) unlist(beta) else as.numeric(beta)
  decay * sum(b^2, na.rm = TRUE)
}

#' Detect (quasi-)separation in a multinomial assignment model
#'
#' @param beta Coefficient matrix: either the \code{(K-1) x (1+p)}
#'   non-reference rows, or a \code{K x (1+p)} matrix whose first row is the
#'   all-zero reference.
#' @param G The design matrix the model was fitted on (without intercept).
#' @param slope_max Flag when any |slope| exceeds this.
#' @param p_eps Flag when any fitted probability is within this of 0 or 1.
#' @return \code{TRUE} if separation is suspected.
#' @noRd
detect_separation <- function(beta, G, slope_max = 10, p_eps = 1e-6) {
  beta <- as.matrix(beta)
  if (!length(beta) || ncol(beta) < 2) return(FALSE)
  slopes <- beta[, -1, drop = FALSE]
  if (any(!is.finite(slopes))) return(TRUE)
  if (max(abs(slopes)) > slope_max) return(TRUE)
  G <- as.matrix(G)
  if (ncol(G) != ncol(beta) - 1L) return(FALSE)
  full <- if (all(beta[1, ] == 0)) beta else rbind(0, beta)
  xb <- cbind(1, G) %*% t(full)
  pr <- exp(xb - apply(xb, 1, max))
  pr <- pr / rowSums(pr)
  any(pr < p_eps | pr > 1 - p_eps)
}
