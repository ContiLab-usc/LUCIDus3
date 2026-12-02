# Shared select -> refit -> record pipeline for all three integration
# strategies.  Until 3.3.0 only the early model did this: it refit on the
# surviving features at Rho = 0 and recorded what the penalty dropped, while
# `lucid(lucid_model = "parallel"/"serial")` returned the penalized candidate
# straight out of tune_lucid().  That meant the coefficients a user read off a
# penalized parallel or serial fit were SHRUNK towards zero -- biased point
# estimates presented as point estimates -- and nothing on the object recorded
# which features had been dropped.  These helpers give all three the same
# contract.


#' Collapse a selection mask to one logical value per feature
#'
#' @param x A logical vector, a \code{K x M} logical matrix, or \code{NULL}.
#' @param n Expected length; used only to build an all-\code{TRUE} fallback.
#' @return A logical vector of length \code{n}.
#' @noRd
.sel_mask <- function(x, n) {
  m <- .selectZ_feature_mask(x)
  if (is.null(m) || length(m) != n) return(rep(TRUE, n))
  as.logical(m)
}


#' Guard a selection mask that kept too little to fit
#'
#' A penalty large enough to zero every feature leaves nothing to fit. The
#' only sensible fallback is to keep all of them, but that must be SAID: an
#' all-\code{TRUE} mask recorded silently is indistinguishable from "the
#' penalty dropped nothing", which is the opposite conclusion. Returns the
#' mask to fit with, plus whether the fallback was taken.
#'
#' An omics block needs \code{min_keep = 2}: LUCID clusters a multivariate
#' profile, so one surviving feature is as unfittable as none, and
#' \code{check_omics_estimable()} rejects a one-feature block on input for the
#' same reason. Exposures are not clustered, so a single survivor is fine
#' there.
#'
#' @param mask A logical vector.
#' @param what Human-readable name of the block, for the warning.
#' @param min_keep Fewest survivors that can still be fitted.
#' @param ceiling Largest penalty that would have retained something, named in
#'   the warning when known. See \code{.penalty_ceiling_G()}.
#' @return A list: \code{mask} (what to fit on), \code{degenerate}, and
#'   \code{what} (the label, so callers can name the block without
#'   re-deriving it).
#' @noRd
.guard_empty_selection <- function(mask, what, min_keep = 1L,
                                   ceiling = NA_real_) {
  n_kept <- sum(mask)
  if (length(mask) == 0 || n_kept >= min_keep) {
    return(list(mask = mask, degenerate = FALSE, what = what))
  }
  lead <- if (n_kept > 0L) {
    paste0("Only ", n_kept, " ", what, " survived the given penalty, and at ",
           "least ", min_keep, " are needed to estimate a cluster mean and ",
           "covariance")
  } else {
    paste0("No ", what, " survived the given penalty")
  }
  ceiling_note <- if (is.finite(ceiling)) {
    paste0(" The largest penalty that retains anything here is about ",
           format(signif(ceiling, 3)), ".")
  } else {
    ""
  }
  warning(lead, ", so the model was refit ",
          "using all of them. The penalty is too large for these data -- try a ",
          "smaller one.", ceiling_note,
          " `$selection` records this as a degenerate selection, ",
          "not as 'nothing was dropped'.", call. = FALSE)
  list(mask = rep(TRUE, length(mask)), degenerate = TRUE, what = what)
}


#' Largest penalty at which a lasso retains any exposure
#'
#' \code{glmnet}'s own \code{lambda[1]} is by construction the smallest
#' penalty that zeroes every coefficient, so it is exactly the ceiling a user
#' needs when their \code{Rho_G} zeroed everything -- the \code{G -> X}
#' M-steps (\code{Mstep_G()} for early, \code{Mstep_GtoX()} per layer for
#' parallel) both hand \code{Rho_G} to \code{glmnet} as \code{lambda}.
#'
#' Returns \code{NA} rather than failing: this is a diagnostic for a warning
#' message, and must never be the reason a fit errors.
#'
#' @param G The exposure design matrix.
#' @param r Responsibilities used by the \code{G -> X} model: an N x K matrix,
#'   or a list of them for a parallel model, which fits one such model per
#'   layer. For a list the ceiling reported is the largest over layers, i.e.
#'   the penalty above which no layer retains anything.
#' @return A single numeric, or \code{NA_real_}.
#' @noRd
.penalty_ceiling_G <- function(G, r) {
  if (is.null(r)) return(NA_real_)
  if (is.list(r)) {
    per_layer <- vapply(r, function(x) .penalty_ceiling_G(G, x), numeric(1))
    if (!any(is.finite(per_layer))) return(NA_real_)
    return(max(per_layer, na.rm = TRUE))
  }
  out <- try({
    fit <- glmnet::glmnet(x = as.matrix(G), y = as.matrix(r),
                          family = "multinomial")
    max(fit$lambda)
  }, silent = TRUE)
  if (inherits(out, "try-error") || !length(out) || !is.finite(out)) {
    return(NA_real_)
  }
  as.numeric(out)
}


#' The responsibilities the \code{G -> X} model was fitted against
#'
#' Which posterior that is depends on the strategy: the early model has one,
#' a parallel model fits one multinomial per layer, and a serial model's
#' \code{selectG} record is stage 1's (see \code{get_selected_G()}), so
#' stage 1's posterior is the relevant one -- itself possibly per-layer, when
#' that stage is a parallel submodel.
#'
#' @param model A fitted model.
#' @param lucid_model One of "early", "parallel", "serial".
#' @return A matrix, a list of matrices, or \code{NULL} if unavailable.
#' @noRd
.r_for_G <- function(model, lucid_model) {
  if (lucid_model == "serial") {
    sm <- model$submodel[[1]]
    if (is.null(sm)) return(NULL)
    return(sm$inclusion.p)
  }
  model$inclusion.p
}


#' Subset an omics block by a feature mask
#'
#' Handles the three shapes \code{Z} takes across the integration strategies:
#' a matrix (early, or one serial stage), a list of matrices (parallel, or a
#' parallel serial stage), and leaves anything else untouched.
#'
#' @param z A matrix or list of matrices.
#' @param masks A logical vector (matrix \code{z}) or list of logical vectors.
#' @return \code{z} restricted to the selected columns.
#' @noRd
.subset_Z <- function(z, masks) {
  if (is.list(z)) {
    if (!is.list(masks)) masks <- rep(list(masks), length(z))
    return(lapply(seq_along(z), function(i) {
      zi <- as.matrix(z[[i]])
      mi <- .sel_mask(masks[[i]], ncol(zi))
      zi[, mi, drop = FALSE]
    }))
  }
  zm <- as.matrix(z)
  zm[, .sel_mask(masks, ncol(zm)), drop = FALSE]
}


#' Build the \code{$selection} record for a fitted, penalized model
#'
#' The record is in the ORIGINAL feature space -- the space the user passed in
#' -- so \code{FALSE} marks a dropped feature. This is deliberately NOT the
#' same thing as \code{$select}, which after the refit describes the reduced
#' dimensions that \code{summary()} and the BIC index into.
#'
#' @param model The penalized candidate chosen by \code{tune_lucid()}.
#' @param lucid_model One of "early", "parallel", "serial".
#' @param Gnames,Znames Original exposure and omics feature names.
#' @param Rho_tuned The penalties that produced this selection.
#' @return A list suitable for assignment to \code{fit$selection}.
#' @noRd
build_selection_record <- function(model, lucid_model, Gnames, Znames, Rho_tuned) {
  rec <- list(Gnames = Gnames, Znames = Znames, Rho = Rho_tuned,
              lucid_model = lucid_model)
  nG <- length(Gnames)
  if (lucid_model == "early") {
    rec$selectG <- stats::setNames(.sel_mask(model$select$selectG, nG), Gnames)
    rec$selectZ <- stats::setNames(.sel_mask(model$select$selectZ, length(Znames)),
                                   Znames)
  } else if (lucid_model == "parallel") {
    rec$selectG <- stats::setNames(.sel_mask(model$select$selectG, nG), Gnames)
    layer_g <- model$select$selectG_layer
    if (is.list(layer_g)) {
      rec$selectG_layer <- lapply(layer_g, function(x) {
        stats::setNames(.sel_mask(x, nG), Gnames)
      })
    }
    rec$selectZ <- lapply(seq_along(Znames), function(i) {
      stats::setNames(.sel_mask(model$select$selectZ[[i]], length(Znames[[i]])),
                      Znames[[i]])
    })
    names(rec$selectZ) <- names(Znames)
  } else {
    # serial: stage 1 owns the only real exposure selection (every later
    # stage's "G" is the previous stage's cluster probabilities, so Rho_G is
    # forced to 0 there); every stage owns a real omics selection.
    sub <- model$submodel
    rec$selectG <- stats::setNames(.sel_mask(sub[[1]]$select$selectG, nG), Gnames)
    rec$selectZ <- lapply(seq_along(sub), function(s) {
      sz <- sub[[s]]$select$selectZ
      zn <- Znames[[s]]
      if (is.list(zn)) {
        out <- lapply(seq_along(zn), function(i) {
          stats::setNames(.sel_mask(sz[[i]], length(zn[[i]])), zn[[i]])
        })
        names(out) <- names(zn)
        out
      } else {
        stats::setNames(.sel_mask(sz, length(zn)), zn)
      }
    })
    names(rec$selectZ) <- paste0("Stage", seq_along(sub))
  }
  rec
}


#' Refit a tuned model on its selected features, unpenalized
#'
#' Selection has already happened, so the refit must be UNPENALIZED: carrying
#' the tuned penalties forward would shrink the surviving coefficients a second
#' time (and, for the early model, abort whenever fewer than two exposures
#' survive, since the lasso M-step needs at least two). The tuned penalties are
#' restored on the returned object for reporting as \code{$Rho}, while
#' \code{$Rho_fit} records the penalties the returned estimates were actually
#' produced under -- all zero. Inference code must read \code{$Rho_fit}.
#'
#' @param model The penalized candidate chosen by \code{tune_lucid()}.
#' @param lucid_model One of "early", "parallel", "serial".
#' @param G,Z,Y,CoG,CoY The ORIGINAL inputs.
#' @param family Outcome family.
#' @param Gnames,Znames Original feature names.
#' @param Rho_tuned The tuned penalties, restored on the result.
#' @param verbose_tune Whether to narrate the selection.
#' @param dots Extra arguments forwarded to \code{estimate_lucid()}.
#' @return The refit model, carrying \code{$selection}, \code{$Rho} and
#'   \code{$Rho_fit}.
#' @noRd
refit_on_selected <- function(model, lucid_model, G, Z, Y, CoG, CoY, family,
                              Gnames, Znames, Rho_tuned, verbose_tune = FALSE,
                              dots = list()) {
  rec <- build_selection_record(model, lucid_model, Gnames, Znames, Rho_tuned)

  # The exposure ceiling is only computed when it is about to be reported, so
  # a normal fit pays nothing for it.  `.r_for_G()` picks the responsibilities
  # the G -> X model was fitted against.
  g_ceiling <- if (any(rec$selectG) || !length(rec$selectG)) {
    NA_real_
  } else {
    .penalty_ceiling_G(G, .r_for_G(model, lucid_model))
  }
  g_guard <- .guard_empty_selection(rec$selectG, "exposure (G) variable",
                                    ceiling = g_ceiling)
  rec$degenerate_G <- g_guard$degenerate
  # Only recorded when it was actually computed: `$selection` is asserted to
  # hold finite values throughout, so an NA placeholder for the (usual) case
  # of a non-degenerate selection would break that invariant.
  if (is.finite(g_ceiling)) rec$ceiling_G <- g_ceiling
  select_G <- g_guard$mask

  # One mask per omics block, guarded the same way.
  guard_z <- function(mask, label) {
    .guard_empty_selection(mask, paste0("omics feature in ", label),
                           min_keep = 2L)
  }
  if (lucid_model == "early") {
    gz <- guard_z(rec$selectZ, "Z")
    deg_blocks <- gz$degenerate
    Z_sel <- .subset_Z(Z, gz$mask)
  } else if (lucid_model == "parallel") {
    gs <- lapply(seq_along(rec$selectZ), function(i) {
      guard_z(rec$selectZ[[i]], paste0("layer ", i))
    })
    deg_blocks <- lapply(gs, `[[`, "degenerate")
    names(deg_blocks) <- names(rec$selectZ)
    Z_sel <- .subset_Z(Z, lapply(gs, `[[`, "mask"))
  } else {
    gs <- lapply(seq_along(rec$selectZ), function(s) {
      m <- rec$selectZ[[s]]
      if (is.list(m)) {
        lapply(seq_along(m), function(i) {
          guard_z(m[[i]], paste0("stage ", s, " layer ", i))
        })
      } else {
        guard_z(m, paste0("stage ", s))
      }
    })
    # mirror selectZ's own shape: a logical per stage, or a list per layer for
    # a stage that is itself a parallel submodel
    deg_blocks <- lapply(gs, function(g) {
      if (is.null(g$mask)) lapply(g, `[[`, "degenerate") else g$degenerate
    })
    names(deg_blocks) <- names(rec$selectZ)
    Z_sel <- lapply(seq_along(gs), function(s) {
      g <- gs[[s]]
      if (is.null(g$mask)) {
        .subset_Z(Z[[s]], lapply(g, `[[`, "mask"))
      } else {
        .subset_Z(Z[[s]], g$mask)
      }
    })
  }
  # The scalar stays exactly as it was -- anything already reading it keeps
  # working -- and the per-block record says WHICH layer or stage was
  # degenerate, which the scalar cannot.
  rec$degenerate_Z <- any(unlist(deg_blocks), na.rm = TRUE)
  rec$degenerate_Z_blocks <- deg_blocks

  if (isTRUE(verbose_tune)) {
    # Keep the established wording ("N/M exposures are selected", "No exposure
    # variables ...") that the early branch printed before this helper existed,
    # so narrated output stays recognisable across versions.
    n_g <- sum(rec$selectG)
    if (rec$degenerate_G) {
      cat("No exposure variables is selected using the given penalty Rho_G, please try a smaller one \n \n")
      cat("LUCID model will be fitted without variable selection on exposures (G) \n \n")
    } else {
      cat(paste0(n_g, "/", length(rec$selectG)), "exposures are selected \n \n")
    }
    n_z <- sum(unlist(lapply(rec$selectZ, function(x) sum(unlist(x)))))
    n_z_tot <- length(unlist(rec$selectZ))
    if (rec$degenerate_Z) {
      cat("No omics variables is selected using the given penalty Rho_Z_Mu and Rho_Z_Cov, please try smaller ones \n \n")
      cat("LUCID model will be fitted without variable selection on omics data (Z) \n \n")
    } else {
      cat(paste0(n_z, "/", n_z_tot), "omics variables are selected \n \n")
    }
    cat("Refitting the selected model without a penalty. \n \n")
  }

  # Everything that shaped the tuned fit must shape the refit too, or the
  # returned model differs from the candidate in more than its penalty.
  carried <- c("init_omic.data.model", "init_impute", "init_par", "n_starts",
               "outcome_penalty", "seed", "tol", "max_itr", "max_tot.itr",
               "modelNames", "verbose", "useY", "Beta_ridge", "outcome_method")
  args <- dots[intersect(names(dots), carried)]
  for (nm in c("init_omic.data.model", "init_impute", "init_par",
               "outcome_penalty", "useY", "Beta_ridge", "outcome_method")) {
    if (is.null(args[[nm]]) && !is.null(model[[nm]])) args[[nm]] <- model[[nm]]
  }
  if (is.null(args$tol) && !is.null(model$em_control$tol)) {
    args$tol <- model$em_control$tol
  }
  if (is.null(args$max_itr) && !is.null(model$em_control$max_itr)) {
    args$max_itr <- model$em_control$max_itr
  }
  if (is.null(args$max_tot.itr) && !is.null(model$em_control$max_tot.itr)) {
    args$max_tot.itr <- model$em_control$max_tot.itr
  }

  K_refit <- if (lucid_model == "early") as.integer(model$K) else model$K
  call_args <- c(list(G = G[, select_G, drop = FALSE], Z = Z_sel, Y = Y,
                      CoG = CoG, CoY = CoY, family = family,
                      lucid_model = lucid_model, K = K_refit,
                      Rho_G = 0, Rho_Z_Mu = 0, Rho_Z_Cov = 0),
                 args)
  invisible(utils::capture.output(
    refit <- do.call(estimate_lucid, call_args)
  ))

  refit$Rho <- Rho_tuned
  # $Rho records what was TUNED (for reporting); $Rho_fit records what the
  # returned estimates were produced under.  boot_lucid() reads $Rho_fit, so a
  # selected-then-refit model is correctly treated as unpenalized and is
  # bootstrapped on its own (reduced) feature set rather than silently refit on
  # the full one.
  refit$Rho_fit <- list(Rho_G = 0, Rho_Z_Mu = 0, Rho_Z_Cov = 0)
  refit$selection <- rec
  refit
}


#' Feature names for a serial model's nested Z structure
#'
#' A serial \code{Z} is a list with one element per stage, each either a
#' matrix (an early-integration stage) or a list of matrices (a parallel
#' stage). Mirrors that shape with the corresponding column names, so
#' \code{\link{build_selection_record}} can report a serial selection in the
#' user's own feature space.
#'
#' @param Z A serial model's \code{Z} input.
#' @return A list shaped like \code{Z}, holding feature-name vectors.
#' @noRd
serial_Znames <- function(Z) {
  out <- lapply(seq_along(Z), function(s) {
    zs <- Z[[s]]
    if (is.list(zs)) {
      nms <- lapply(seq_along(zs), function(i) {
        cn <- colnames(as.matrix(zs[[i]]))
        if (is.null(cn)) paste0("Z_", s, "_", i, "_", seq_len(ncol(as.matrix(zs[[i]])))) else cn
      })
      names(nms) <- if (is.null(names(zs))) paste0("Layer", seq_along(zs)) else names(zs)
      nms
    } else {
      cn <- colnames(as.matrix(zs))
      if (is.null(cn)) paste0("Z_", s, "_", seq_len(ncol(as.matrix(zs)))) else cn
    }
  })
  names(out) <- paste0("Stage", seq_along(Z))
  out
}
