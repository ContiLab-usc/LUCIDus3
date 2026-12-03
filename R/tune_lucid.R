#' @title Wrapper for LUCID Model and Penalty Tuning
#' @description Fit a grid of LUCID models over candidate numbers of latent
#' clusters \code{K} and (optionally) L1 penalties \code{Rho_G},
#' \code{Rho_Z_Mu}, and \code{Rho_Z_Cov}. The input format for \code{K} differs
#' by \code{lucid_model}. For "early", use an integer vector (for example,
#' \code{2:4}). For "parallel", use a list of vectors/integers, one per layer
#' (for example, \code{list(2:3, 2:3, 2)}). For "serial", use a nested list as
#' required by the serial model.
#' @param G Exposures, a numeric vector, matrix, or data frame. Categorical
#' variables should be transformed into dummy variables.
#' @param Z Omics data. If "early", an N by M matrix. If "parallel", a list of
#' matrices (same N). If "serial", a list matching the serial model structure.
#' @param Y Outcome, a numeric vector. Binary outcomes should be coded as 0/1.
#' @param CoG Optional covariates for the G-to-X model.
#' @param CoY Optional covariates for the X-to-Y model.
#' @param family Outcome family: "normal" or "binary".
#' @param K Candidate latent-cluster values in model-specific format.
#' @param lucid_model LUCID model type: "early", "parallel", or "serial".
#' @param Rho_G Scalar or vector penalty for exposure coefficients in the
#' G-to-X model. \code{CoG} covariates are included unpenalized. Vector tuning
#' is supported for all three integration strategies. For "serial" the penalty
#' applies to stage 1 only, since a later stage's "G" is the previous stage's
#' cluster probabilities rather than an exposure.
#' @param Rho_Z_Mu Scalar or vector penalty for cluster-specific Z means. Vector
#' tuning is supported for all three integration strategies; for "serial" it
#' applies to every stage.
#' @param Rho_Z_Cov Scalar or vector penalty for cluster-specific Z covariance
#' matrices. Vector tuning is supported for all three integration strategies;
#' for "serial" it applies to every stage. Note that \code{Rho_Z_Cov} earns no
#' degrees-of-freedom credit in the BIC, so tuning it alone can only raise BIC
#' -- see \code{\link{summary_lucid}}.
#' @param verbose_tune Logical; print tuning progress if \code{TRUE}.
#' @param parallel How to fit the grid points: \code{"no"} (default, serial),
#' \code{"multicore"} (fork-based \code{parallel::mclapply}, not on Windows),
#' or \code{"snow"} (a local \code{PSOCK} cluster). Grid points are independent
#' fits, so wall time drops roughly \code{ncpus}-fold. Selection and the tuning
#' table are unchanged -- only the order of console messages may differ.
#' @param ncpus Number of workers when \code{parallel != "no"}. Default 1.
#' @param cl Optional \code{parallel} cluster to reuse for \code{parallel =
#' "snow"}; when \code{NULL} a local one is created, has \pkg{LUCIDus} loaded on
#' it, and is shut down before returning.
#' @param ... Additional arguments passed to \code{\link{estimate_lucid}},
#' including \code{outcome_penalty} (for \code{family = "binary"}, use
#' \code{"firth"} to fit every grid point's outcome model with Firth's
#' penalized logistic regression instead of plain \code{glm()}). Do not
#' pass \code{verbose} here -- \code{verbose_tune} already controls
#' \code{estimate_lucid()}'s verbosity during tuning and a \code{verbose}
#' passed through \code{...} is dropped (with a warning) to avoid a
#' duplicate-argument error.
#' @return A list holding the tuning table, every fitted candidate, and the
#' selected model. The element names differ by \code{lucid_model}:
#' \itemize{
#'   \item "early": \code{tune_list}, \code{res_model}, \code{best_model}
#'   \item "parallel" and "serial": \code{tune_K}, \code{model_list},
#'     \code{model_opt}
#' }
#'
#' The tuning table has one row per grid point, in the order the candidates were
#' fitted, and the fitted-model list is aligned with it by position. Its columns
#' are the grid coordinates -- \code{K} (one column per layer for "parallel";
#' a list column holding each candidate's per-stage \code{K} for "serial")
#' together with \code{Rho_G}, \code{Rho_Z_Mu} and \code{Rho_Z_Cov} --
#' followed by \code{BIC}.
#'
#' Selection is on \code{BIC}, minimised over the rows. For "early" and
#' "parallel" this is the penalized BIC of Eq 18: the full parameter count is
#' reduced by one for each variable deselected by the penalty, so a sparser fit
#' is not charged for coefficients it has driven to zero. For "serial" it is
#' the sum of the stages' own BICs (Eq 26 treats the stages as independent
#' sub-models), so \eqn{\log N} is charged once per stage. Penalties are
#' tuned for every strategy, "serial" included, as of 3.3.0 -- a serial grid
#' crosses the \code{K} candidates with the penalty combinations, and
#' \code{Rho_G} applies to stage 1 only, since a later stage's "G" is the
#' previous stage's cluster probabilities rather than an exposure. A candidate
#' whose EM algorithm failed records \code{NA} and is skipped; if every
#' candidate fails, an error is raised rather than a model returned, and it
#' distinguishes a structural data problem from non-convergence. Ties are
#' broken by taking the first minimising row.
#'
#' Note that the returned optimum is the penalized fit itself. It is
#' \code{\link{lucid}}, not this function, that refits the selected variables
#' without a penalty and records \code{$selection} -- so estimates taken
#' straight from \code{best_model} or \code{model_opt} here are shrunk
#' towards zero. Because that refit is on the reduced feature set, the BIC
#' \code{summary()} reports for a \code{\link{lucid}} fit need not equal the
#' \code{BIC} in this table that selected it.
#'
#' @section Parameter counting and BIC caveats:
#' The covariance contribution to \code{BIC} is charged as
#' \eqn{K M (M + 1) / 2} -- the \emph{unconstrained} count -- regardless of
#' the \code{mclust} geometry named by \code{init_omic.data.model} -- which
#' is BIC-selected by default and usually has fewer free parameters. The default is kept for
#' reproducibility of previously reported values; set
#' \code{options(LUCIDus.geometry_df = TRUE)}, or pass
#' \code{summary(fit, geometry_df = TRUE)}, for the geometry-aware count. See
#' \code{\link{summary_lucid}} for the full list of caveats.
#'
#' \code{Rho_Z_Cov} earns no degrees-of-freedom credit, and that is Eq 18's own
#' definition rather than an omission: the penalized BIC is
#' \eqn{D - D_G - D_Z}, one credit per deselected \emph{variable}, never per
#' zeroed covariance entry. Crediting graphical-lasso sparsity would be an
#' extension beyond the paper and would change which candidate is selected, so
#' it is held in place by a test (see
#' \code{tests/testthat/test-paper-equations-oracle.R}). BIC is also not
#' comparable across \code{lucid_model}; \code{summary()} prints the basis of
#' the number it reports.
#' @export
#' @examples
#' \dontrun{
#' G <- sim_data$G
#' Z <- sim_data$Z
#' Y <- sim_data$Y_normal
#' tune_early <- tune_lucid(G = G, Z = Z, Y = Y, lucid_model = "early", K = 2:3)
#' tune_rho <- tune_lucid(
#'   G = G, Z = Z, Y = Y, lucid_model = "early", K = 2,
#'   Rho_G = c(0, 0.1), Rho_Z_Mu = c(0, 5), Rho_Z_Cov = c(0, 0.1)
#' )
#'
#' # parallel and serial tune over penalties too, and their tables carry the
#' # Rho_* columns
#' Zp <- list(sim_data$Z[, 1:5], sim_data$Z[, 6:10])
#' tune_par <- tune_lucid(G = G, Z = Zp, Y = Y, lucid_model = "parallel",
#'                        K = list(2, 2), Rho_Z_Mu = c(0, 20))
#' tune_ser <- tune_lucid(G = G, Z = Zp, Y = Y, lucid_model = "serial",
#'                        K = list(2, 2), Rho_Z_Mu = c(0, 20))
#' tune_ser$tune_K
#' }
tune_lucid <-
function (G, Z, Y, CoG = NULL, CoY = NULL, family = c("normal",
    "binary"), K, lucid_model = c("early", "parallel", "serial"),
    Rho_G = 0, Rho_Z_Mu = 0, Rho_Z_Cov = 0, verbose_tune = FALSE,
    parallel = c("no", "multicore", "snow"), ncpus = 1L, cl = NULL,
    ...)
{
    # Evaluate the data now. With parallel = "snow" the per-candidate fitting
    # closure is serialized to socket workers; an argument still unevaluated
    # (a promise such as `d$G`) would be evaluated on the worker, where the
    # caller's objects do not exist ("object 'd' not found").
    force(G); force(Z); force(Y); force(CoG); force(CoY)
    family <- normalize_family_label(family)
    parallel <- match.arg(parallel)
    ncpus <- as.integer(ncpus)
    dots <- .drop_colliding_dot(list(...), "verbose")
    # Resolve once, as estimate_lucid() does for the same reason: forwarding
    # the raw, unresolved 3-element default to tune_lucid_auxi() (whose own
    # default is only c("early", "parallel")) made match.arg() reject it
    # there, so tune_lucid() could not actually be called without naming
    # lucid_model explicitly, despite its signature advertising a default.
    lucid_model <- match.arg(lucid_model)
    if (lucid_model == "early" || lucid_model == "parallel") {
        tune_lucid_auxi(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
            family = family, K = K, lucid_model = lucid_model,
            Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov,
            verbose_tune = verbose_tune, parallel = parallel,
            ncpus = ncpus, cl = cl, ...)
    }
    else if (lucid_model == "serial") {
        # Serial used to refuse a penalty vector outright ("can't tune for
        # multiple regualrities for now"), so a serial model could be FIT with
        # a penalty but never tuned over one.  It now gets the same
        # penalty grid the early and parallel branches have, crossed with the
        # K grid.  Rho_G still applies to stage 1 only -- every later stage's
        # "G" is the previous stage's cluster probabilities, and
        # estimate_lucid() forces Rho_G to 0 there.
        rho_grid <- expand.grid(Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu,
                                Rho_Z_Cov = Rho_Z_Cov)
        if (all(!sapply(K, is.list))) {
            K_list = expand_list_grid(K)
            for (i in 1:length(K_list)) {
                K_list[[i]] <- K_list[[i]][-length(K_list[[i]])]
                all_not_lists <- all(!sapply(K_list[[i]], is.list))
                if (all_not_lists) {
                  K_list[[i]] = unlist(K_list[[i]])
                }
            }
        }
        else {
            K_list = expand_list_grid(K)
            for (i in 1:length(K_list)) {
                K_list[[i]] <- K_list[[i]][-length(K_list[[i]])]
                for (j in 1:length(K_list[[i]])) {
                  if (length(K_list[[i]][[j]]) > 1) {
                    names(K_list[[i]][[j]]) = NULL
                    K_list[[i]][[j]] <- as.list(K_list[[i]][[j]])
                  }
                }
            }
        }
        n_K <- length(K_list)
        n_rho <- nrow(rho_grid)
        m <- n_K * n_rho
        bic <- rep(NA_real_, m)
        if (verbose_tune && m > 1) {
            cat("Tuning LUCID model \n \n")
        }
        # Wrapped in try(), matching the early/parallel branches above:
        # one candidate K failing to converge (e.g. too many clusters for
        # the sample size) used to crash the whole tuning run instead of
        # being skipped like it is for early/parallel.
        # Grid point i enumerates (K candidate, penalty combination), the same
        # row order the table below reports.
        fit_one <- function(i) {
            k_idx <- ((i - 1L) %/% n_rho) + 1L
            r_idx <- ((i - 1L) %% n_rho) + 1L
            try(do.call(estimate_lucid, c(list(G = G, Z = Z, Y = Y,
                CoG = CoG, CoY = CoY, family = family, lucid_model = "serial",
                K = K_list[[k_idx]], Rho_G = rho_grid$Rho_G[r_idx],
                Rho_Z_Mu = rho_grid$Rho_Z_Mu[r_idx],
                Rho_Z_Cov = rho_grid$Rho_Z_Cov[r_idx], verbose = verbose_tune),
                dots)), silent = TRUE)
        }
        model_list <- run_tune_grid(m, fit_one, parallel, ncpus, cl)
        for (i in 1:m) {
            if (!("try-error" %in% class(model_list[[i]]))) {
                bic[i] <- cal_bic_serial(model_list[[i]])
            }
        }
        if (all(is.na(bic))) {
            stop(.tune_all_failed_message(model_list), call. = FALSE)
        }
        min_bic <- min(bic, na.rm = TRUE)
        # [1] guards against ties: which() can return several indices, and
        # `[[` with a length > 1 index does recursive indexing, not selection.
        model_opt_index <- which(bic == min_bic)[1]
        # The table now carries one row per (K, penalty) grid point, with named
        # columns -- it used to be an unnamed one-column list-matrix plus `bic`,
        # with no Rho_* columns at all, contradicting this function's own @return.
        tune_K <- data.frame(
            K = I(rep(K_list, each = n_rho)),
            Rho_G = rep(rho_grid$Rho_G, times = n_K),
            Rho_Z_Mu = rep(rho_grid$Rho_Z_Mu, times = n_K),
            Rho_Z_Cov = rep(rho_grid$Rho_Z_Cov, times = n_K),
            BIC = bic
        )
        return(list(tune_K = tune_K, model_list = model_list,
            model_opt = model_list[[model_opt_index]]))
    }
}

#' Drop a \code{...}-forwarded argument that would collide with one this
#' function already sets explicitly
#'
#' \code{tune_lucid()}/\code{tune_lucid_auxi()} call
#' \code{estimate_lucid(..., verbose = verbose_tune, ...)} inside each grid
#' point's fit closure: \code{verbose_tune} already controls
#' \code{estimate_lucid()}'s own \code{verbose} during tuning, so if a caller
#' also passes \code{verbose} through \code{tune_lucid()}'s/\code{lucid()}'s
#' own \code{...}, R raises "formal argument matched by multiple actual
#' arguments" instead of fitting anything. Stripping it here (with a warning
#' pointing at the right knob) turns that crash into a working call.
#'
#' @param dots The result of \code{list(...)} at the call site.
#' @param name The colliding argument name to drop if present.
#' @return \code{dots} with \code{name} removed, if it was present.
#' @noRd
.drop_colliding_dot <- function(dots, name = "verbose") {
  if (name %in% names(dots)) {
    warning(sprintf(
      paste0("tune_lucid()/lucid(): '%s' was supplied via ... but is ",
             "already set internally during tuning (see '%s_tune'); the ",
             "value you passed is being ignored to avoid a ",
             "duplicate-argument error. Use '%s_tune' instead."),
      name, name, name), call. = FALSE)
    dots[[name]] <- NULL
  }
  dots
}

#' Grid search over K and penalties, for "early" and "parallel"
#'
#' Fits every combination of \code{K} and the penalty grids, records each
#' candidate's BIC (\code{NA} if it fails to converge, via \code{try()}), and
#' returns the lowest-BIC fit. \code{tune_lucid()}'s serial branch implements
#' the equivalent logic itself rather than calling this, since serial's
#' \code{K} has a different (nested-list) structure.
#'
#' @param G,Z,Y,CoG,CoY Exposure, omics, outcome, and optional covariate data.
#' @param family "normal" or "binary".
#' @param K Candidate cluster counts: a vector (early) or a list of per-layer
#'   vectors (parallel).
#' @param lucid_model "early" or "parallel".
#' @param Rho_G,Rho_Z_Mu,Rho_Z_Cov Candidate penalty grids.
#' @param verbose_tune Whether to print tuning progress.
#' @param ... Passed to \code{\link{estimate_lucid}}.
#' @return A list: \code{tune_K}/\code{tune_list} (the grid with BIC per
#'   row), \code{model_list} (every candidate fit, or a \code{try-error}),
#'   and \code{best_model}/\code{model_opt} (the lowest-BIC fit).
#' @noRd
tune_lucid_auxi <-
function (G, Z, Y, CoG = NULL, CoY = NULL, family = "normal",
    K = 2:5, lucid_model = c("early", "parallel"), Rho_G = 0,
    Rho_Z_Mu = 0, Rho_Z_Cov = 0, verbose_tune = FALSE,
    parallel = "no", ncpus = 1L, cl = NULL, ...)
{
    # See tune_lucid(): socket workers cannot evaluate the caller's promises.
    force(G); force(Z); force(Y); force(CoG); force(CoY)
    family <- normalize_family_label(family)
    dots <- .drop_colliding_dot(list(...), "verbose")
    if (match.arg(lucid_model) == "early") {
        # Validate the whole K grid up front: without this, a bad candidate
        # (e.g. a typo'd K = 1) only surfaced once its own grid row failed
        # inside estimate_lucid() and was silently recorded as NA below,
        # rather than as a clear error about the tuning grid itself.
        check_K(K)
        tune_list <- expand.grid(K, Rho_G, Rho_Z_Mu, Rho_Z_Cov)
        colnames(tune_list) <- c("K", "Rho_G", "Rho_Z_Mu", "Rho_Z_Cov")
        m <- nrow(tune_list)
        tune_list$BIC <- rep(0, m)
        if (verbose_tune && m > 1) {
            cat("Tuning LUCID model \n \n")
        }
        fit_one <- function(i) {
            try(do.call(estimate_lucid, c(list(G = G, Z = Z, Y = Y, CoG = CoG,
                CoY = CoY, family = family, lucid_model = "early",
                K = tune_list[i, 1], Rho_G = tune_list[i, 2],
                Rho_Z_Mu = tune_list[i, 3], Rho_Z_Cov = tune_list[i, 4],
                verbose = verbose_tune), dots)), silent = TRUE)
        }
        res_model <- run_tune_grid(m, fit_one, parallel, ncpus, cl)
        for (i in 1:m) {
            if ("try-error" %in% class(res_model[[i]])) {
                tune_list[i, 5] <- NA
            }
            else {
                tune_list[i, 5] <- summary(res_model[[i]])$BIC
            }
        }
        if (all(is.na(tune_list[, 5]))) {
            stop(.tune_all_failed_message(res_model), call. = FALSE)
        }
        x <- min(tune_list[, 5], na.rm = TRUE)
        # [1] guards against ties: which() can return several indices, and
        # `[[` with a length > 1 index does recursive indexing, not selection.
        best_model <- res_model[[which(tune_list[, 5] == x)[1]]]
        return(list(best_model = best_model, tune_list = tune_list, 
            res_model = res_model))
    }
    else if (match.arg(lucid_model) == "parallel") {
        K_list = K
        K_matrix <- as.matrix(expand.grid(K_list))
        if (min(K_matrix) < 2) {
            stop("minimum K should be 2")
        }
        rho_grid <- expand.grid(Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu,
            Rho_Z_Cov = Rho_Z_Cov)
        n_k <- nrow(K_matrix)
        n_rho <- nrow(rho_grid)
        n_total <- n_k * n_rho
        if (verbose_tune && n_total > 1) {
            cat("Tuning LUCID model \n \n")
        }
        bic <- rep(NA_real_, n_total)
        tune_rows <- vector(mode = "list", length = n_total)
        # flat index idx maps to (i, j) exactly as the old nested loop did:
        # idx = (i - 1) * n_rho + j
        fit_grid_point <- function(idx) {
            i <- ((idx - 1L) %/% n_rho) + 1L
            j <- ((idx - 1L) %% n_rho) + 1L
            try(do.call(estimate_lucid, c(list(G = G, Z = Z, Y = Y,
              CoG = CoG, CoY = CoY, family = family, lucid_model = "parallel",
              K = as.numeric(K_matrix[i, ]), Rho_G = rho_grid$Rho_G[j],
              Rho_Z_Mu = rho_grid$Rho_Z_Mu[j], Rho_Z_Cov = rho_grid$Rho_Z_Cov[j],
              verbose = verbose_tune), dots)), silent = TRUE)
        }
        model_list <- run_tune_grid(n_total, fit_grid_point, parallel, ncpus, cl)
        for (idx in seq_len(n_total)) {
            i <- ((idx - 1L) %/% n_rho) + 1L
            j <- ((idx - 1L) %% n_rho) + 1L
            fit <- model_list[[idx]]
            if (!("try-error" %in% class(fit))) {
                bic[idx] <- cal_bic_parallel(fit)
            }
            tune_rows[[idx]] <- c(as.numeric(K_matrix[i, ]),
              rho_grid$Rho_G[j], rho_grid$Rho_Z_Mu[j], rho_grid$Rho_Z_Cov[j],
              bic[idx])
        }
        tune_K <- as.data.frame(do.call(rbind, tune_rows))
        k_names <- paste0("K", seq_len(ncol(K_matrix)))
        colnames(tune_K) <- c(k_names, "Rho_G", "Rho_Z_Mu", 
            "Rho_Z_Cov", "BIC")
        if (all(is.na(tune_K$BIC))) {
            stop(.tune_all_failed_message(model_list), call. = FALSE)
        }
        min_bic <- min(tune_K$BIC, na.rm = TRUE)
        model_opt_index <- which(tune_K$BIC == min_bic)[1]
        return(list(tune_K = tune_K, model_list = model_list, 
            model_opt = model_list[[model_opt_index]]))
    }
}

#' Error text for "every grid candidate failed"
#'
#' Blaming the tuning grid is right when a candidate hit a numerical wall, but
#' wrong when every candidate failed for the same structural reason (bad input
#' shape, an unestimable omics feature, a family/outcome mismatch) -- a user
#' told to "try different tuning parameters" will change the penalty grid
#' forever and never fix their data. Distinguish the two by whether the
#' underlying error looks like a validation failure.
#'
#' @param model_list The list of candidate fits, some \code{try-error}s.
#' @return A character string for \code{stop()}.
#' @noRd
.tune_all_failed_message <- function(model_list) {
  detail <- .last_try_error_message(model_list)
  structural <- grepl(paste0("no observed value|must be|should be|cannot be|",
                             "has no |does not match|requires|coded as"),
                      detail, ignore.case = TRUE)
  if (structural) {
    paste0("No LUCID model could be fitted, and the failure looks structural ",
           "rather than numerical -- changing the tuning grid will not help. ",
           "Error from the last candidate: ", detail)
  } else {
    paste0("LUCID model fails to converge given current tuning parameters. ",
           "Last candidate's error: ", detail)
  }
}


#' Pull the underlying error message out of the last try-error in a list
#'
#' `tune_lucid_auxi()`/`tune_lucid()`'s grid loops record a \code{try-error}
#' object for every candidate that fails, then swallow it into a generic
#' "fails to converge" message once every candidate has failed -- which used
#' to make a genuine EM non-convergence indistinguishable from an unrelated
#' error (e.g. a missing optional dependency) raised inside
#' \code{estimate_lucid()}. This surfaces the actual message from the last
#' failing candidate instead.
#'
#' @param model_list A list of fitted models and/or \code{try-error} objects.
#' @return The condition message of the last \code{try-error} in
#'   \code{model_list}, or \code{"(no error detail available)"} if none is
#'   found.
#' @noRd
.last_try_error_message <- function(model_list) {
    is_error <- vapply(model_list, function(x) inherits(x, "try-error"), logical(1))
    if (!any(is_error)) {
        return("(no error detail available)")
    }
    last_error <- model_list[is_error][[sum(is_error)]]
    msg <- conditionMessage(attr(last_error, "condition"))
    trimws(msg)
}

#' Evaluate a tuning grid, serially or across worker processes
#'
#' \code{fit_one(i)} fits grid point \code{i} and returns the fitted model or a
#' \code{try-error}. Results come back in grid order regardless of
#' \code{parallel}, so the caller's BIC scoring and selection are unchanged.
#'
#' @param n Number of grid points.
#' @param fit_one Function of one integer index returning a fit or try-error.
#' @param parallel \code{"no"}, \code{"multicore"}, or \code{"snow"}.
#' @param ncpus Worker count when \code{parallel != "no"}.
#' @param cl Optional cluster to reuse for \code{"snow"}.
#' @return A length-\code{n} list of fits / try-errors, in grid order.
#' @keywords internal
#' @noRd
run_tune_grid <- function(n, fit_one, parallel = "no", ncpus = 1L, cl = NULL) {
  ncpus <- as.integer(ncpus)
  # Socket ("snow") workers receive fit_one serialized; any promise left in its
  # environment would be evaluated there, without the caller's objects.
  if (identical(parallel, "snow")) .force_env_promises(environment(fit_one))
  # check_na() re-runs inside every candidate fit, so its high-missingness
  # advisory used to repeat once per grid point (times n_starts, times every
  # bootstrap replicate).  It is a statement about the DATA, which every
  # candidate shares, so report it once for the whole grid and muffle the
  # rest.  Only this warning class is muffled; everything else propagates.
  seen_missingness <- FALSE
  fit_one <- local({
    inner <- fit_one
    function(i) {
      withCallingHandlers(inner(i), lucid_missingness_warning = function(w) {
        if (seen_missingness) invokeRestart("muffleWarning")
        seen_missingness <<- TRUE
      })
    }
  })
  if (parallel == "multicore" && .Platform$OS.type == "windows") {
    warning("parallel = 'multicore' is not available on Windows; ",
            "tuning serially. Use parallel = 'snow' instead.", call. = FALSE)
    parallel <- "no"
  }
  if (parallel == "no" || n <= 1L || is.na(ncpus) || ncpus <= 1L) {
    return(lapply(seq_len(n), fit_one))
  }
  if (parallel == "multicore") {
    return(parallel::mclapply(seq_len(n), fit_one, mc.cores = ncpus,
                              mc.preschedule = FALSE))
  }
  # snow: a bare PSOCK worker has no LUCIDus, so build and prime a cluster.
  if (is.null(cl)) {
    cl <- parallel::makePSOCKcluster(ncpus)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    ok <- parallel::clusterEvalQ(cl, requireNamespace("LUCIDus", quietly = TRUE))
    if (!all(unlist(ok))) {
      stop("parallel = 'snow' needs the installed LUCIDus package on the ",
           "workers. Install LUCIDus, pass a prepared 'cl', or use ",
           "parallel = 'multicore'.", call. = FALSE)
    }
  }
  parallel::parLapply(cl, seq_len(n), fit_one)
}

#' Evaluate every promise bound in an environment
#'
#' Used before a closure is sent to socket workers, so that arguments such as
#' \code{G = d$G} travel as values rather than as expressions to be evaluated
#' on a worker that has no \code{d}.
#'
#' @param env An environment (a function's evaluation frame).
#' @return \code{env}, invisibly.
#' @keywords internal
#' @noRd
.force_env_promises <- function(env) {
  if (!is.environment(env) || identical(env, globalenv()) ||
      isNamespace(env) || identical(env, baseenv()) || identical(env, emptyenv())) {
    return(invisible(env))
  }
  for (nm in setdiff(ls(env, all.names = TRUE), "...")) {
    try(get(nm, envir = env, inherits = FALSE), silent = TRUE)
  }
  invisible(env)
}

#' Cartesian product of nested tuning-grid values, preserving list structure
#'
#' Expands a list of candidate-value vectors (or nested lists of them, for a
#' serial model's per-stage grid) into one list per combination, recursing
#' from the last element inward.
#'
#' @param lst A list of candidate-value vectors or nested lists.
#' @return A list of combinations, each itself a list with one element per
#'   position in \code{lst}.
#' @noRd
expand_list_grid <-
function (lst)
{
    if (length(lst) == 0) {
        return(list(list(list())))
    }
    first_element <- lst[[1]]
    rest_of_list <- lst[-1]
    expanded_rest <- expand_list_grid(rest_of_list)
    grid <- expand.grid(first_element)
    result <- list()
    for (i in 1:nrow(grid)) {
        for (j in 1:length(expanded_rest)) {
            combined_element <- c(list(unlist(grid[i, ])), expanded_rest[[j]])
            result <- c(result, list(combined_element))
        }
    }
    return(result)
}
