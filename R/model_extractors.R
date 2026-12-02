# User-facing extractor functions that take a fitted LUCID model (any of the
# three model types, auto-detected from its class) and pull out one specific
# thing: selected exposures, selected omics features, hard cluster
# assignment, or the top-N most important omics features. None of these
# compute anything new -- they normalize fields/logic that already exist on
# the fitted object (or, for feature importance, in
# `plot_cluster_omic_profile.R`) into one consistent, class-generic entry
# point, so a user never has to branch on model type themselves.

#' Detect which LUCID model type a fitted object is
#'
#' @param model A fitted LUCID model.
#' @return "early", "parallel", or "serial".
#' @noRd
.detect_lucid_model <- function(model) {
  if (inherits(model, "early_lucid")) return("early")
  if (inherits(model, "lucid_parallel")) return("parallel")
  if (inherits(model, "lucid_serial")) return("serial")
  stop("`model` must be a fitted LUCID model (early_lucid, lucid_parallel, ",
      "or lucid_serial), as returned by estimate_lucid() or lucid(); got ",
      "class '", paste(class(model), collapse = "/"), "'.", call. = FALSE)
}

#' Resolve a \code{layer} argument (integer index or layer name) to an index
#'
#' \code{get_selected_G()}/\code{get_selected_Z()} document \code{layer} as
#' accepting either form, but \code{selectG_layer}/\code{selectZ} are plain
#' unnamed lists on the fitted object -- so a name has to be matched against
#' \code{names(Z)} (the user's own layer names, if \code{Z} was a named list)
#' or, failing that, the same default "Layer i" labels
#' \code{plot_cluster_omic_profile()}/\code{.layer_labels()} would show.
#'
#' @param layer An integer index, a layer name, or \code{NULL}.
#' @param Z The model's (or stage's) own \code{Z}, used only for its names.
#' @param n Number of layers, for the default-label fallback and for
#'   validating an integer index.
#' @return An integer index, or \code{NULL} if \code{layer} was \code{NULL}.
#' @noRd
.resolve_layer_index <- function(layer, Z, n) {
  if (is.null(layer)) return(NULL)
  if (is.numeric(layer)) {
    idx <- as.integer(layer)
    if (is.na(idx) || idx < 1L || idx > n) {
      stop(sprintf("layer = %s is out of range: this model has %d layer(s).",
                   layer, n), call. = FALSE)
    }
    return(idx)
  }
  nm <- names(Z)
  if (!is.null(nm) && layer %in% nm) return(which(nm == layer)[1])
  labs <- .layer_labels(Z, n)
  idx <- which(labs == layer)
  if (length(idx)) return(idx[1])
  stop(sprintf("layer = \"%s\" not found. Available layers: %s.", layer,
              paste(if (!is.null(nm)) nm else labs, collapse = ", ")),
      call. = FALSE)
}

#' Collapse a selectZ entry to one logical value per feature
#'
#' A layer's \code{selectZ} is either a plain logical vector (one entry per
#' feature) or a \code{K x M} logical matrix (one entry per cluster per
#' feature, for a per-cluster selection); this collapses either shape to one
#' logical value per feature, \code{TRUE} if the feature is selected in at
#' least one cluster.
#'
#' @param x A logical vector, a logical matrix, or \code{NULL}.
#' @return A logical vector (one entry per feature), or \code{NULL} if
#'   \code{x} is \code{NULL}.
#' @noRd
.selectZ_feature_mask <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.null(dim(x))) as.logical(x) else colSums(x) > 0
}

#' Recursively compute the hard (argmax) cluster assignment
#'
#' Walks the same matrix-or-list structure as \code{inclusion.p}: a matrix
#' leaf becomes one hard assignment per row (via \code{nnet::which.is.max()},
#' matching \code{predict_lucid()}'s own tie-breaking convention exactly); a
#' list recurses.
#'
#' @param p An \code{inclusion.p}-shaped matrix or (possibly nested) list of
#'   matrices.
#' @return The same shape as \code{p}, with each matrix leaf replaced by a
#'   numeric vector of hard cluster labels (\code{1, ..., K}).
#' @noRd
.hard_assign_recursive <- function(p) {
  if (is.list(p)) {
    return(lapply(p, .hard_assign_recursive))
  }
  p <- as.matrix(p)
  as.numeric(vapply(seq_len(nrow(p)), function(i) nnet::which.is.max(p[i, ]),
                    numeric(1)))
}

#' Mark a selection mask that came from a degenerate selection
#'
#' When a penalty retained too little to fit, \code{refit_on_selected()} refits
#' on the whole block. The recorded mask still describes what the PENALTY did,
#' so on its own it contradicts the model it came from: at \code{Rho_G = 0.2}
#' on \code{sim_data} the mask is all-\code{FALSE} while the fit used every
#' exposure. Hence both a warning and an attribute -- the warning for
#' interactive use, the attribute so programmatic callers can branch without
#' parsing text.
#'
#' @param x The mask (or list of masks) about to be returned.
#' @param degenerate A logical, or a (possibly nested) list of them; the value
#'   is marked if any element is \code{TRUE}.
#' @param what Human-readable name of what was selected.
#' @param ceiling Largest penalty that would have retained something, if known.
#' @return \code{x}, with \code{attr(, "degenerate")} set when degenerate.
#' @noRd
.flag_degenerate <- function(x, degenerate, what, ceiling = NA_real_) {
  flat <- unlist(degenerate, use.names = FALSE)
  if (!length(flat) || !any(flat, na.rm = TRUE)) return(x)
  attr(x, "degenerate") <- TRUE
  ceiling_note <- if (length(ceiling) == 1L && is.finite(ceiling)) {
    paste0(" The largest penalty that retains anything here is about ",
           format(signif(ceiling, 3)), ".")
  } else {
    ""
  }
  warning(what, " selection was degenerate: the penalty retained too few ",
          "features, so the model was refit on ALL of them. This mask reports ",
          "what the penalty did, not what the returned model used.",
          ceiling_note,
          " See `$selection$degenerate_G`/`$selection$degenerate_Z`.",
          call. = FALSE)
  x
}


#' Extract selected (retained) exposures from a fitted LUCID model
#'
#' Reports the exposure selection \strong{in the original feature space}: one
#' entry per exposure as supplied, \code{FALSE} where the penalty dropped it.
#'
#' It reads \code{model$selection} when present -- the record
#' \code{\link{lucid}} writes after refitting unpenalized on the surviving
#' features -- and falls back to \code{model$select} for
#' \code{\link{estimate_lucid}} output, which is never refit. The
#' distinction matters: after the refit, \code{model$select} describes the
#' \emph{reduced} dimensions and is all \code{TRUE}, so reading it reported
#' "nothing was dropped" on exactly the fits where something was. (Before
#' 3.3.0 this function read \code{select}, and \code{selection} had no
#' readers at all.)
#'
#'
#' @section Degenerate selections:
#' A penalty large enough to retain too little to fit is handled by refitting on
#' the whole block, which leaves the recorded mask describing what the
#' \emph{penalty} did rather than what the returned model used -- all
#' \code{FALSE} for a fit that used every feature. When that happened, this
#' function warns and sets \code{attr(, "degenerate")} to \code{TRUE} on its
#' result, and the warning names the largest penalty that would have retained
#' something (from \code{glmnet}'s own \code{lambda} path, for exposures).
#' \code{summary()} reports the same thing, and \code{$selection} carries
#' \code{degenerate_G}, \code{degenerate_Z} and the per-block
#' \code{degenerate_Z_blocks}.
#' For a serial model this is stage 1's selection. Stage 1 is the only stage
#' whose "G" is the cohort's actual exposures -- from stage 2 on, "G" is the
#' previous stage's posterior cluster probabilities, so there is nothing there
#' for an exposure-selection result to describe.
#'
#' @param model A fitted \code{early_lucid}, \code{lucid_parallel}, or
#'   \code{lucid_serial} object.
#' @param layer For a parallel model only: which layer's own exposure
#'   selection to return (an integer index or a layer name). If \code{NULL}
#'   (the default), returns the union across layers (selected in at least one
#'   layer) -- ignored for early and serial.
#' @return A named logical vector, one entry per exposure \emph{as supplied},
#'   \code{TRUE} where retained. On a fit made without any penalty every
#'   entry is \code{TRUE}.
#' @examples
#' idx <- 1:200
#' G <- sim_data$G[idx, ]
#' Z <- sim_data$Z[idx, ]
#' Y_normal <- sim_data$Y_normal[idx, ]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y_normal, lucid_model = "early",
#'                       family = "normal", K = 2, Rho_G = 0.1,
#'                       max_itr = 10, max_tot.itr = 30)
#' get_selected_G(fit)
#' @export
get_selected_G <- function(model, layer = NULL) {
  lucid_model <- .detect_lucid_model(model)
  # $selection is the record in the ORIGINAL feature space, written by lucid()
  # when a penalty selected features and the model was then refit on the
  # survivors.  $select, after that refit, describes the REDUCED dimensions
  # (all TRUE), so reading it reported "nothing was dropped" on exactly the
  # fits where something was.  Prefer $selection; fall back to $select for
  # estimate_lucid() output, which is never refit.
  sel <- model$selection
  if (!is.null(sel) && !is.null(sel$selectG)) {
    mask <- if (lucid_model == "parallel" && !is.null(layer) &&
                !is.null(sel$selectG_layer)) {
      idx <- .resolve_layer_index(layer, model$Z, length(sel$selectG_layer))
      sel$selectG_layer[[idx]]
    } else {
      sel$selectG
    }
    nm <- names(mask)
    if (is.null(nm)) nm <- sel$Gnames[seq_along(mask)]
    out <- stats::setNames(as.logical(mask), nm)
    return(.flag_degenerate(out, sel$degenerate_G, "Exposure (G)",
                            sel$ceiling_G))
  }
  if (lucid_model == "serial") {
    # stage 1's own selection only -- see the roxygen above for why
    model <- model$submodel[[1]]
    lucid_model <- .detect_lucid_model(model)
  }
  mask <- if (lucid_model == "parallel" && !is.null(layer)) {
    idx <- .resolve_layer_index(layer, model$Z, length(model$select$selectG_layer))
    model$select$selectG_layer[[idx]]
  } else {
    model$select$selectG
  }
  # var.names$Gnames is the exposures followed by any CoG covariate names
  # (estimate_lucid() builds it as `c(Gnames, CoGnames)`); selectG only ever
  # covers the exposure portion, so take just the leading names that match.
  stats::setNames(mask, model$var.names$Gnames[seq_along(mask)])
}

#' Extract selected (retained) omics features from a fitted LUCID model
#'
#' Reports the omics selection \strong{in the original feature space}: one
#' entry per feature as supplied, \code{FALSE} where the penalty dropped it.
#'
#' Like \code{\link{get_selected_G}} it prefers \code{model$selection} over
#' \code{model$select}, and it collapses any per-cluster selection matrix (a
#' parallel layer's \code{selectZ} can be \code{K x M} rather than a plain
#' vector) to one logical value per feature. A feature counts as deselected
#' when the penalty drove its mean to zero in \emph{every} cluster, which is
#' Eq 18's "effect estimates are 0 across all latent clusters"; both the early
#' and the parallel M-step use that rule as of 3.3.0 (early previously tested
#' whether the cluster means \emph{differed}, which also dropped a feature
#' whose means were equal but large).
#'
#' Unlike exposure selection, every stage of a serial model has a meaningful
#' omics selection, so this returns a per-stage breakdown rather than one
#' stage's alone.
#'
#' @section Degenerate selections:
#' As for \code{\link{get_selected_G}}: when a penalty retained too few
#' features in a block, that block was refit on all of them, so this function
#' warns and sets \code{attr(, "degenerate")}. The warning names the specific
#' layer or stage, read from \code{$selection$degenerate_Z_blocks} -- asking
#' for one layer does not warn about a different one.
#'
#' @param model A fitted \code{early_lucid}, \code{lucid_parallel}, or
#'   \code{lucid_serial} object.
#' @param layer For a parallel model (or a serial stage that is itself a
#'   parallel sub-model): which layer's own omics selection to return. If
#'   \code{NULL} (the default), returns a named list, one entry per layer.
#' @param stage For a serial model only: which stage's own omics selection to
#'   return. If \code{NULL} (the default), returns a named list, one entry
#'   per stage (each shaped like this function's early/parallel return,
#'   depending on that stage's own type).
#' @return A named logical vector (early; parallel with \code{layer} given),
#'   a named list of logical vectors (parallel with \code{layer = NULL}), or
#'   a named list of per-stage results (serial).
#' @examples
#' idx <- 1:200
#' G <- sim_data$G[idx, ]
#' Z <- sim_data$Z[idx, ]
#' Y_normal <- sim_data$Y_normal[idx, ]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y_normal, lucid_model = "early",
#'                       family = "normal", K = 2, Rho_Z_Mu = 5,
#'                       max_itr = 10, max_tot.itr = 30)
#' get_selected_Z(fit)
#' @export
get_selected_Z <- function(model, layer = NULL, stage = NULL) {
  lucid_model <- .detect_lucid_model(model)

  # See get_selected_G(): prefer the original-feature-space record.
  sel <- model$selection
  if (!is.null(sel) && !is.null(sel$selectZ)) {
    out <- sel$selectZ
    # The per-block record mirrors selectZ's shape, so the same index path
    # narrows the flag to exactly the block being returned -- without it, a
    # single collapsed scalar would warn about layer 2 when layer 1 was asked
    # for.  Older objects carry only the scalar; fall back to it.
    deg <- sel$degenerate_Z_blocks
    if (is.null(deg)) deg <- sel$degenerate_Z
    flag <- function(x, d, label) {
      .flag_degenerate(x, d, if (nzchar(label)) paste0("Omics (Z) ", label)
                             else "Omics (Z)")
    }
    if (lucid_model == "early") return(flag(out, deg, ""))
    if (lucid_model == "parallel") {
      if (is.null(layer)) return(flag(out, deg, ""))
      idx <- .resolve_layer_index(layer, model$Z, length(out))
      d <- if (is.list(deg) && idx <= length(deg)) deg[[idx]] else deg
      return(flag(out[[idx]], d, paste0("layer ", idx)))
    }
    # serial
    if (!is.null(stage)) {
      idx <- .resolve_layer_index(stage, model$Z, length(out))
      out <- out[[idx]]
      d <- if (is.list(deg) && idx <= length(deg)) deg[[idx]] else deg
      label <- paste0("stage ", idx)
      if (!is.null(layer) && is.list(out)) {
        lidx <- .resolve_layer_index(layer, model$Z[[idx]], length(out))
        out <- out[[lidx]]
        if (is.list(d) && lidx <= length(d)) d <- d[[lidx]]
        label <- paste0(label, " layer ", lidx)
      }
      return(flag(out, d, label))
    }
    return(flag(out, deg, ""))
  }

  extract_early_or_parallel <- function(m, layer) {
    m_type <- .detect_lucid_model(m)
    if (m_type == "early") {
      return(stats::setNames(.selectZ_feature_mask(m$select$selectZ),
                             m$var.names$Znames))
    }
    # parallel
    if (!is.null(layer)) {
      idx <- .resolve_layer_index(layer, m$Z, length(m$select$selectZ))
      return(stats::setNames(.selectZ_feature_mask(m$select$selectZ[[idx]]),
                             m$var.names$Znames[[idx]]))
    }
    masks <- lapply(seq_along(m$select$selectZ), function(i) {
      stats::setNames(.selectZ_feature_mask(m$select$selectZ[[i]]),
                      m$var.names$Znames[[i]])
    })
    names(masks) <- .layer_labels(m$Z, length(masks))
    masks
  }

  if (lucid_model != "serial") {
    return(extract_early_or_parallel(model, layer))
  }

  # serial: per-stage breakdown, each shaped like the early/parallel result
  submodels <- model$submodel
  out <- lapply(submodels, extract_early_or_parallel, layer = layer)
  names(out) <- .layer_labels(model$Z, length(out), "Stage")
  if (!is.null(stage)) {
    # Was unvalidated: an out-of-range integer returned NULL and a name had to
    # match the "Stage i" label exactly, where the `layer` path gives a clear
    # error listing what is available.
    return(out[[.resolve_layer_index(stage, model$Z, length(out))]])
  }
  out
}

#' Extract the hard cluster assignment from a fitted LUCID model
#'
#' Computes the maximum-a-posteriori cluster label for every observation
#' directly from \code{model$inclusion.p}, with no need to re-run prediction
#' or supply \code{G}/\code{Z}/\code{Y} again. Shaped exactly like
#' \code{predict_lucid()}'s own \code{pred.x}: a numeric vector for early, a
#' list by layer for parallel, and a list by stage (recursively shaped) for
#' serial. Labels run \code{1, ..., K}, matching Eq 21 and the row names used
#' by \code{summary()}.
#'
#' @param model A fitted \code{early_lucid}, \code{lucid_parallel}, or
#'   \code{lucid_serial} object.
#' @return A numeric vector (early), a named list by layer (parallel), or a
#'   named list by stage (serial, each element shaped like the above
#'   depending on that stage's own type).
#' @examples
#' idx <- 1:200
#' G <- sim_data$G[idx, ]
#' Z <- sim_data$Z[idx, ]
#' Y_normal <- sim_data$Y_normal[idx, ]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y_normal, lucid_model = "early",
#'                       family = "normal", K = 2,
#'                       max_itr = 10, max_tot.itr = 30)
#' table(get_cluster_assignment(fit))
#' @export
get_cluster_assignment <- function(model) {
  .detect_lucid_model(model)  # validates model's class; result unused here
  .hard_assign_recursive(model$inclusion.p)
}

#' Extract the top-N most important omics features from a fitted LUCID model
#'
#' Reuses \code{plot_cluster_omic_profile()}'s own feature-ranking criterion
#' (see its documentation for what "separation" means) rather than
#' introducing a second ranking rule: this is the same score
#' \code{plot_cluster_omic_profile()} sorts features by, just returned as
#' data instead of a plot. One panel is produced per relevant unit -- the
#' whole omics matrix for early, one per layer for parallel, and for serial
#' one per stage (or one per layer within a stage that is itself parallel).
#'
#' @param model A fitted \code{early_lucid}, \code{lucid_parallel}, or
#'   \code{lucid_serial} object.
#' @param top_n Number of top features to return per panel (default 10). If
#'   a panel has fewer features than \code{top_n}, all of them are returned.
#' @param importance Ranking criterion: "separation" (between-cluster spread
#'   over within-cluster SD, the default), "range", or "sd" of the cluster
#'   means -- identical meaning to \code{plot_cluster_omic_profile()}'s own
#'   \code{importance} argument.
#' @return A named list, one entry per panel (layer/stage), each a named
#'   numeric vector of the top \code{top_n} features by \code{importance},
#'   sorted descending.
#' @examples
#' idx <- 1:200
#' G <- sim_data$G[idx, ]
#' Z <- sim_data$Z[idx, ]
#' Y_normal <- sim_data$Y_normal[idx, ]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y_normal, lucid_model = "early",
#'                       family = "normal", K = 2,
#'                       max_itr = 10, max_tot.itr = 30)
#' get_top_omics_features(fit, top_n = 3)
#' @export
get_top_omics_features <- function(model, top_n = 10,
                                   importance = c("separation", "range", "sd")) {
  .detect_lucid_model(model)  # validates model's class
  importance <- match.arg(importance)
  if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n < 1) {
    stop("`top_n` must be a single positive integer.", call. = FALSE)
  }
  panels <- .lucid_omic_panels(model)
  lapply(panels, function(p) {
    score <- .feature_importance(p, importance)
    n_keep <- min(as.integer(top_n), length(score))
    sort(score, decreasing = TRUE)[seq_len(n_keep)]
  })
}
