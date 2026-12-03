# =============================================================================
# Bootstrap engine (3.2.2, extended in 3.3.1): fixed or drawn resamples, optional forked
# parallelism, warm-started refits, per-replicate stability diagnostics, and a
# long results table. boot_lucid() (R/boot_lucid.R) is the user-facing entry.
# =============================================================================

#' Number of EM starts a bootstrap refit should use
#'
#' Reuses the \code{n_starts} the supplied model was fitted with (a serial
#' model's stages share one setting, read from stage 1).
#'
#' @param model A fitted LUCID model.
#' @return A positive integer, 1 if the model does not record it.
#' @noRd
model_n_starts <- function(model) {
  ns <- if (inherits(model, "lucid_serial") && length(model$submodel) > 0) {
    model$submodel[[1]]$em_control$n_starts
  } else {
    model$em_control$n_starts
  }
  ns <- suppressWarnings(as.integer(ns)[1])
  if (length(ns) == 0 || is.na(ns) || ns < 1L) 1L else ns
}

#' Refit one bootstrap replicate: warm start plus optional extra starts
#'
#' The primary fit is warm-started from the reference model
#' (\code{boot_init = "reference"}) or uses the model's own initialization
#' (\code{"default"}). Each of \code{boot_n_starts} extra fits uses a random
#' initialization. The primary fit is kept unless an extra fit's
#' log-likelihood beats it by more than \code{switch_tol}; that case is a
#' "mode switch" -- the replicate landed in a different solution than the
#' reference -- and is recorded.
#'
#' @param fit_fun \code{function(init_model, init_par, seed)} returning a fit.
#' @param model The reference fit.
#' @param boot_init "reference" or "default".
#' @param boot_n_starts Number of extra random starts.
#' @param switch_tol Log-likelihood margin required to switch away from the
#'   primary fit.
#' @param seed Base seed for this replicate.
#' @return \code{list(fit, mode_switch)}; \code{fit} is \code{NULL} if every
#'   start failed.
#' @noRd
boot_refit <- function(fit_fun, model, boot_init, boot_n_starts, switch_tol, seed) {
  loglik_of <- function(f) {
    if (is.null(f)) return(-Inf)
    ll <- if (inherits(f, "lucid_serial")) {
      sum(vapply(f$submodel, function(s) as.numeric(s$likelihood), numeric(1)))
    } else as.numeric(f$likelihood)
    if (length(ll) != 1L || !is.finite(ll)) -Inf else ll
  }
  try_fit <- function(init_model, init_par, seed) {
    out <- NULL
    invisible(utils::capture.output(
      out <- tryCatch(suppressWarnings(fit_fun(init_model, init_par, seed)),
                      error = function(e) NULL)))
    out
  }
  base_init_par <- if (is.null(model$init_par)) "mclust" else model$init_par
  primary <- try_fit(if (identical(boot_init, "reference")) model else NULL,
                     base_init_par, seed)
  best <- primary
  best_ll <- loglik_of(primary)
  mode_switch <- FALSE
  if (boot_n_starts > 0L) {
    for (s in seq_len(boot_n_starts)) {
      cand <- try_fit(NULL, "random", seed + s * 7919L)
      ll <- loglik_of(cand)
      margin <- if (is.finite(best_ll)) switch_tol else 0
      if (is.finite(ll) && ll > best_ll + margin) {
        best <- cand
        best_ll <- ll
        mode_switch <- TRUE
      }
    }
  }
  list(fit = best, mode_switch = mode_switch)
}

#' Cluster-assignment units (stage x layer) of a fitted model
#'
#' @param fit An \code{early_lucid}, \code{lucid_parallel} or
#'   \code{lucid_serial} object.
#' @return A list of units, each \code{list(key, stage, layer, p)} where
#'   \code{p} is the unit's \code{N x K} posterior probability matrix.
#' @noRd
cluster_units <- function(fit) {
  subs <- if (inherits(fit, "lucid_serial")) fit$submodel else list(fit)
  out <- list()
  for (s in seq_along(subs)) {
    sm <- subs[[s]]
    if (inherits(sm, "lucid_parallel")) {
      for (l in seq_along(sm$inclusion.p)) {
        out[[length(out) + 1L]] <- list(key = paste0("S", s, ".L", l), stage = s,
                                        layer = l, p = as.matrix(sm$inclusion.p[[l]]))
      }
    } else {
      out[[length(out) + 1L]] <- list(key = paste0("S", s, ".L1"), stage = s,
                                      layer = 1L, p = as.matrix(sm$inclusion.p))
    }
  }
  out
}

#' Per-replicate stability diagnostics, computed after alignment
#'
#' @param rep_fit The aligned replicate fit (or \code{NULL}).
#' @param model The reference fit.
#' @param indices The replicate's row indices into the original data.
#' @param mode_switch From \code{\link{boot_refit}}.
#' @return A list: \code{ok}, \code{converged}, \code{separation},
#'   \code{mode_switch}, \code{ari} (named, one per unit) and \code{size}
#'   (named expected size of every non-reference cluster).
#' @noRd
replicate_diagnostics <- function(rep_fit, model, indices, mode_switch = FALSE) {
  ref_units <- cluster_units(model)
  keys <- vapply(ref_units, `[[`, character(1), "key")
  size_names <- unlist(lapply(ref_units, function(u) {
    if (ncol(u$p) < 2) character(0) else paste0(u$key, ".cluster", seq.int(2, ncol(u$p)))
  }))
  empty <- list(ok = FALSE, converged = NA, separation = NA, mode_switch = mode_switch,
                ari = stats::setNames(rep(NA_real_, length(keys)), keys),
                size = stats::setNames(rep(NA_real_, length(size_names)), size_names))
  if (is.null(rep_fit)) return(empty)
  rep_units <- cluster_units(rep_fit)
  if (length(rep_units) != length(ref_units)) return(empty)
  ari <- vapply(seq_along(ref_units), function(i) {
    pr <- rep_units[[i]]$p
    pf <- ref_units[[i]]$p[indices, , drop = FALSE]
    if (!identical(dim(pr), dim(pf))) return(NA_real_)
    tryCatch(mclust::adjustedRandIndex(max.col(pr, ties.method = "first"),
                                       max.col(pf, ties.method = "first")),
             error = function(e) NA_real_)
  }, numeric(1))
  names(ari) <- keys
  size <- unlist(lapply(rep_units, function(u) {
    if (ncol(u$p) < 2) numeric(0) else colSums(u$p)[-1]
  }))
  if (length(size) != length(size_names)) size <- rep(NA_real_, length(size_names))
  names(size) <- size_names
  em <- rep_fit$em_control
  list(ok = TRUE,
       converged = isTRUE(em$converged),
       separation = isTRUE(any(unlist(em$separation), na.rm = TRUE)),
       mode_switch = mode_switch, ari = ari, size = size)
}

#' Run the bootstrap replicates
#'
#' Replaces \code{boot::boot()} so the resamples can be supplied
#' (\code{boot_indices}, e.g. the same resamples for several outcomes) and
#' replicates can run on several cores with results that do not depend on
#' the number of cores (each replicate gets its own pre-drawn seed). Returns
#' an object of class \code{"boot"} so \code{boot::boot.ci()} and
#' \code{gen_ci()} work unchanged.
#'
#' @param data The combined data frame (one row per subject).
#' @param stat_fun Statistic \code{function(data, indices, seed, ...)}
#'   returning \code{list(par, diag)}.
#' @param stat_args Further arguments to \code{stat_fun}.
#' @param t0 The observed-data parameter vector (the supplied model).
#' @param R Number of replicates (ignored when \code{boot_indices} is given).
#' @param boot_indices Optional list of index vectors.
#' @param ncores Number of cores for forked parallelism (1 = sequential).
#' @param cl Optional \pkg{parallel} cluster (socket/"snow"); used instead of
#'   forking when supplied. Its workers must have \pkg{LUCIDus} installed.
#' @param verbose Show a progress bar (sequential only).
#' @return An object of class \code{"boot"} with extra components
#'   \code{indices} and \code{diagnostics} (a list, one per replicate).
#' @noRd
run_lucid_bootstrap <- function(data, stat_fun, stat_args, t0, R,
                                boot_indices = NULL, ncores = 1L, cl = NULL,
                                verbose = FALSE) {
  n <- nrow(data)
  if (is.null(boot_indices)) {
    R <- as.integer(R)
    if (is.na(R) || R < 1L) stop("'R' should be a positive integer", call. = FALSE)
    boot_indices <- lapply(seq_len(R), function(i) sample.int(n, n, replace = TRUE))
  } else {
    if (!is.list(boot_indices) || !length(boot_indices)) {
      stop("'boot_indices' should be a non-empty list of row-index vectors", call. = FALSE)
    }
    boot_indices <- lapply(boot_indices, function(ix) {
      ix <- as.integer(ix)
      if (anyNA(ix) || any(ix < 1L) || any(ix > n)) {
        stop("'boot_indices' contains indices outside 1..", n, call. = FALSE)
      }
      ix
    })
    R <- length(boot_indices)
  }
  seeds <- sample.int(.Machine$integer.max - 1e5L, R)
  ncores <- max(1L, as.integer(ncores))
  if (.Platform$OS.type == "windows" && ncores > 1L) {
    warning("ncores > 1 is not supported on Windows; running sequentially.",
            call. = FALSE)
    ncores <- 1L
  }
  pb <- if (ncores == 1L && is.null(cl) && isTRUE(verbose)) {
    progress::progress_bar$new(total = R)
  } else NULL
  one <- function(j) {
    if (!is.null(pb)) pb$tick()
    res <- tryCatch(do.call(stat_fun, c(list(data = data, indices = boot_indices[[j]],
                                             seed = seeds[j]), stat_args)),
                    error = function(e) NULL)
    if (is.null(res)) {
      res <- list(par = stats::setNames(rep(NA_real_, length(t0)), names(t0)),
                  diag = list(ok = FALSE))
    }
    res
  }
  res <- if (!is.null(cl)) {
    # Socket workers receive `one` serialized: evaluate everything it refers to
    # here, so nothing is left to be evaluated where the caller's objects do
    # not exist (see .force_env_promises() in tune_lucid.R).
    .force_env_promises(environment(one))
    parallel::parLapply(cl, seq_len(R), one)
  } else if (ncores > 1L) {
    parallel::mclapply(seq_len(R), one, mc.cores = ncores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(R), one)
  }
  res <- lapply(res, function(r) {
    if (inherits(r, "try-error") || is.null(r$par)) {
      list(par = stats::setNames(rep(NA_real_, length(t0)), names(t0)),
           diag = list(ok = FALSE))
    } else r
  })
  t <- do.call(rbind, lapply(res, function(r) as.numeric(r$par)))
  if (is.null(dim(t))) t <- matrix(t, nrow = R)
  out <- list(t0 = t0, t = t, R = R, data = data, seed = seeds,
              statistic = stat_fun, sim = "ordinary", stype = "i",
              call = match.call(), strata = rep(1, n), weights = rep(1 / n, n),
              indices = boot_indices,
              diagnostics = lapply(res, `[[`, "diag"))
  class(out) <- "boot"
  attr(out, "boot_type") <- "boot"
  out
}

#' Summarize replicate diagnostics into stability tables
#'
#' @param boot The object from \code{\link{run_lucid_bootstrap}}.
#' @param model The reference fit.
#' @return A list: \code{units} (per stage x layer: mean/median ARI, share of
#'   replicates with ARI < 0.5, reference and bootstrap cluster sizes),
#'   \code{replicates} (per replicate status) and \code{mode_switch_rate}.
#' @noRd
summarize_boot_stability <- function(boot, model) {
  diags <- boot$diagnostics
  units <- cluster_units(model)
  rep_tab <- data.frame(
    replicate = seq_along(diags),
    valid = apply(boot$t, 1, function(r) all(is.finite(r))),
    converged = vapply(diags, function(d) if (is.null(d$converged)) NA else as.logical(d$converged), logical(1)),
    mode_switch = vapply(diags, function(d) isTRUE(d$mode_switch), logical(1)),
    separation = vapply(diags, function(d) if (is.null(d$separation)) NA else as.logical(d$separation), logical(1)),
    min_ari = vapply(diags, function(d) {
      if (is.null(d$ari) || all(is.na(d$ari))) NA_real_ else min(d$ari, na.rm = TRUE)
    }, numeric(1))
  )
  unit_rows <- lapply(units, function(u) {
    ari <- vapply(diags, function(d) {
      if (is.null(d$ari) || is.na(d$ari[u$key])) NA_real_ else unname(d$ari[u$key])
    }, numeric(1))
    rows <- list()
    for (k in seq_len(max(1L, ncol(u$p) - 1L))) {
      if (ncol(u$p) < 2) break
      nm <- paste0(u$key, ".cluster", k + 1L)
      sz <- vapply(diags, function(d) {
        if (is.null(d$size) || is.na(d$size[nm])) NA_real_ else unname(d$size[nm])
      }, numeric(1))
      rows[[k]] <- data.frame(
        stage = u$stage, layer = u$layer, cluster = k + 1L,
        ari_mean = mean(ari, na.rm = TRUE), ari_median = stats::median(ari, na.rm = TRUE),
        prop_ari_below_0.5 = mean(ari < 0.5, na.rm = TRUE),
        size_ref = sum(u$p[, k + 1L]),
        size_q025 = unname(stats::quantile(sz, 0.025, na.rm = TRUE)),
        size_median = stats::median(sz, na.rm = TRUE),
        size_q975 = unname(stats::quantile(sz, 0.975, na.rm = TRUE)))
    }
    do.call(rbind, rows)
  })
  list(units = do.call(rbind, unit_rows), replicates = rep_tab,
       mode_switch_rate = mean(rep_tab$mode_switch, na.rm = TRUE))
}

#' Tidy table of bootstrap estimates and confidence intervals
#'
#' Turns a \code{\link{boot_lucid}} result into one row per parameter, with
#' the point estimate (the supplied model), the percentile confidence
#' interval, the share of replicates agreeing in sign with the point estimate
#' and the bias-corrected normal interval. Besides the model coefficients it
#' reports two derived quantities per stage and layer: the omics mean
#' difference of each non-reference cluster from the reference cluster
#' ("mu_diff"), and the expected size of each non-reference cluster.
#'
#' @param boot The list returned by \code{\link{boot_lucid}}.
#' @param model The fitted model passed to \code{boot_lucid()}.
#' @param stage_names Optional labels for the stages (serial) used in the
#'   \code{Stage} column and in transition terms; default "Stage1", ...
#' @param layer_names Optional labels for the omics layers within a stage
#'   (parallel stages); default "Layer1", ...
#' @param conf Confidence level for the percentile and normal intervals.
#' @return A data frame with columns \code{Stage}, \code{Layer},
#'   \code{Block} ("Beta (X ~ G)", "mu_diff (cl2 - cl1)", "cluster-2 size",
#'   "Gamma (Y ~ X)"), \code{Term}, \code{Estimate}, \code{n_boot},
#'   \code{CI_low}, \code{CI_high} (percentile), \code{same_sign},
#'   \code{CI_excl_0} (Beta and Gamma rows), \code{median},
#'   \code{norm_lower}, \code{norm_upper}, and \code{Cluster} (the
#'   non-reference cluster the row refers to). For a stage-to-stage
#'   coefficient, \code{Term} names the previous stage and layer, e.g.
#'   "1mon_Metabolome" with \code{stage_names = c("1mon", ...)} and
#'   \code{layer_names = c(..., "Metabolome")}.
#' @examples
#' \donttest{
#' G <- sim_data$G[1:150, , drop = FALSE]
#' Z <- sim_data$Z[1:150, , drop = FALSE]
#' Y <- sim_data$Y_normal[1:150]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y, lucid_model = "early",
#'                       family = "normal", K = 2, seed = 1008)
#' b <- suppressWarnings(boot_lucid(G = G, Z = Z, Y = Y, model = fit, R = 5))
#' head(boot_lucid_table(b, fit))
#' }
#' @export
boot_lucid_table <- function(boot, model, stage_names = NULL, layer_names = NULL,
                             conf = 0.95) {
  bt <- if (inherits(boot, "boot")) boot else boot$bootstrap
  if (is.null(bt) || is.null(bt$t)) stop("'boot' should be the result of boot_lucid()", call. = FALSE)
  t0 <- bt$t0
  tt <- bt$t
  nm <- names(t0)
  alpha <- (1 - conf) / 2
  z <- stats::qnorm(1 - alpha)
  subs <- if (inherits(model, "lucid_serial")) model$submodel else list(model)
  S <- length(subs)
  if (is.null(stage_names)) stage_names <- paste0("Stage", seq_len(S))
  if (length(stage_names) != S) stop("'stage_names' must have one entry per stage", call. = FALSE)
  max_layers <- max(vapply(subs, function(sm) if (inherits(sm, "lucid_parallel")) length(sm$K) else 1L, integer(1)))
  if (is.null(layer_names)) layer_names <- paste0("Layer", seq_len(max_layers))
  if (length(layer_names) < max_layers) stop("'layer_names' must have one entry per layer", call. = FALSE)

  stats_row <- function(est, draws, keep_sig) {
    draws <- as.numeric(draws)
    ok <- is.finite(draws)
    n_ok <- sum(ok)
    lo <- hi <- med <- nl <- nu <- ss <- NA_real_
    if (n_ok >= 2) {
      q <- stats::quantile(draws[ok], c(alpha, 1 - alpha), names = FALSE)
      lo <- q[1]; hi <- q[2]
      med <- stats::median(draws[ok])
      bias <- mean(draws[ok]) - est
      se <- stats::sd(draws[ok])
      nl <- est - bias - z * se
      nu <- est - bias + z * se
      ss <- mean(sign(draws[ok]) == sign(est))
    }
    data.frame(Estimate = est, n_boot = n_ok, CI_low = lo, CI_high = hi,
               same_sign = ss,
               CI_excl_0 = if (keep_sig && !is.na(lo)) (lo > 0 | hi < 0) else NA,
               median = med, norm_lower = nl, norm_upper = nu)
  }
  prefix <- if (inherits(model, "lucid_serial")) function(s) paste0("Stage", s, "::") else function(s) ""
  # Map a transition label (as built by build_serial_transition_labels_boot)
  # to the user's stage/layer names.
  map_term <- function(term, K_prev_of) {
    m <- regmatches(term, regexec("^Stage([0-9]+)\\.Layer([0-9]+)\\.cluster([0-9]+)$", term))[[1]]
    if (length(m) == 4) {
      p <- as.integer(m[2]); l <- as.integer(m[3]); k <- as.integer(m[4])
      base <- paste0(stage_names[p], "_", layer_names[l])
      return(if (K_prev_of(p, l) > 2) paste0(base, ".cluster", k) else base)
    }
    m <- regmatches(term, regexec("^Stage([0-9]+)\\.cluster([0-9]+)$", term))[[1]]
    if (length(m) == 3) {
      p <- as.integer(m[2]); k <- as.integer(m[3])
      return(if (K_prev_of(p, 1L) > 2) paste0(stage_names[p], ".cluster", k) else stage_names[p])
    }
    term
  }
  K_of <- function(s, l) {
    sm <- subs[[s]]
    as.integer(if (inherits(sm, "lucid_parallel")) sm$K[l] else sm$K)
  }
  diag_size <- function(key) {
    vapply(bt$diagnostics, function(d) {
      if (is.null(d$size) || is.na(d$size[key])) NA_real_ else unname(d$size[key])
    }, numeric(1))
  }
  rows <- list()
  add <- function(df) rows[[length(rows) + 1L]] <<- df
  for (s in seq_len(S)) {
    sm <- subs[[s]]
    par_stage <- inherits(sm, "lucid_parallel")
    nL <- if (par_stage) length(sm$K) else 1L
    pre <- prefix(s)
    for (l in seq_len(nL)) {
      lay <- if (par_stage) layer_names[l] else layer_names[1]
      lp <- if (par_stage) paste0("Layer", l, ".") else ""
      K <- K_of(s, l)
      # --- Beta block
      beta_idx <- which(startsWith(nm, paste0(pre, lp)) &
                          !grepl("^Y\\.", sub("^Stage[0-9]+::", "", nm)))
      for (j in beta_idx) {
        loc <- sub(paste0("^", gsub("([.()])", "\\\\\\1", pre), gsub("([.()])", "\\\\\\1", lp)), "", nm[j])
        mm <- regmatches(loc, regexec("^(.*)\\.cluster([0-9]+)$", loc))[[1]]
        if (length(mm) != 3) next
        feat <- mm[2]; k <- as.integer(mm[3])
        # Beta entries are those whose feature is a G-side term; mu entries
        # (omics feature names) are handled below via the model's Znames.
        znames <- if (par_stage) sm$var.names$Znames[[l]] else sm$var.names$Znames
        if (feat %in% znames && !(feat %in% c("(Intercept)", "intercept"))) next
        if (feat == "intercept") feat <- "(Intercept)"
        term <- map_term(feat, K_of)
        if (K > 2) term <- paste0(term, " [cluster", k, "]")
        add(cbind(data.frame(Stage = stage_names[s], Layer = lay, Block = "Beta (X ~ G)",
                             Term = term, Cluster = k, stringsAsFactors = FALSE),
                  stats_row(t0[j], tt[, j], TRUE)))
      }
      # --- mu_diff block
      znames <- if (par_stage) sm$var.names$Znames[[l]] else sm$var.names$Znames
      for (f in znames) {
        c1 <- match(paste0(pre, lp, f, ".cluster1"), nm)
        if (is.na(c1)) next
        for (k in seq.int(2, K)) {
          ck <- match(paste0(pre, lp, f, ".cluster", k), nm)
          if (is.na(ck)) next
          term <- if (K > 2) paste0(f, " [cluster", k, "]") else f
          add(cbind(data.frame(Stage = stage_names[s], Layer = lay,
                               Block = "mu_diff (cl2 - cl1)", Term = term, Cluster = k,
                               stringsAsFactors = FALSE),
                    stats_row(t0[ck] - t0[c1], tt[, ck] - tt[, c1], FALSE)))
        }
      }
      # --- cluster size block
      p_ref <- as.matrix(if (par_stage) sm$inclusion.p[[l]] else sm$inclusion.p)
      for (k in seq.int(2, K)) {
        key <- paste0("S", s, ".L", l, ".cluster", k)
        term <- if (K > 2) paste0("expected n [cluster", k, "]") else "expected n"
        add(cbind(data.frame(Stage = stage_names[s], Layer = lay, Block = "cluster-2 size",
                             Term = term, Cluster = k, stringsAsFactors = FALSE),
                  stats_row(sum(p_ref[, k]), diag_size(key), FALSE)))
      }
    }
    # --- Gamma block (final stage only). A plain early model's template
    # (lucid_early_par_vector) does not prefix the outcome terms with "Y.";
    # there they are the entries without a ".cluster<k>" suffix.
    plain_early <- !inherits(model, "lucid_serial") && !par_stage
    g_idx <- if (plain_early) {
      which(!grepl("\\.cluster[0-9]+$", nm))
    } else {
      which(startsWith(nm, paste0(pre, "Y.")))
    }
    for (j in g_idx) {
      loc <- if (plain_early) nm[j] else sub(paste0("^", pre, "Y\\."), "", nm[j])
      k <- NA_integer_
      m <- regmatches(loc, regexec("^Layer([0-9]+)_LC([0-9]+)$", loc))[[1]]
      if (length(m) == 3) {
        l <- as.integer(m[2]); k <- as.integer(m[3])
        term <- paste0(stage_names[s], "_", layer_names[l])
        if (K_of(s, l) > 2) term <- paste0(term, " [cluster", k, "]")
      } else if (grepl("^LC[0-9]+$", loc) && !par_stage) {
        k <- as.integer(sub("^LC", "", loc))
        term <- if (K_of(s, 1L) > 2) paste0(stage_names[s], " [cluster", k, "]") else stage_names[s]
      } else {
        term <- if (loc %in% c("Intercept", "intercept")) "(Intercept)" else loc
      }
      add(cbind(data.frame(Stage = stage_names[s], Layer = "Y", Block = "Gamma (Y ~ X)",
                           Term = term, Cluster = k, stringsAsFactors = FALSE),
                stats_row(t0[j], tt[, j], TRUE)))
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
