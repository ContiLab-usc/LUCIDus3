#' Fit a lucid model for integrated analysis on exposure, outcome and multi-omics data, allowing for tuning
#'
#'
#' @param G Exposures, a numeric vector, matrix, or data frame. Categorical variable
#' should be transformed into dummy variables. If a matrix or data frame, rows
#' represent observations and columns correspond to variables.
#' @param Z Omics data. If "early", an N by M matrix. If "parallel", a list,
#' each element i is a matrix with N rows and P_i features. If "serial", a list,
#' each element i is either a matrix with N rows and p_i features, or a list with
#' two or more matrices with N rows. Every omics block must hold at least 2
#' features: LUCID clusters a multivariate omics profile, so a single-feature
#' block has no structure to cluster on and is rejected.
#' @param Y Outcome, a numeric vector. Categorical variable is not allowed. Binary
#' outcome should be coded as 0 and 1.
#' @param lucid_model Specifying LUCID model, "early" for early integration, "parallel" for lucid in parallel,
#' "serial" for lucid in serial
#' @param CoG Optional, covariates to be adjusted for estimating the latent cluster.
#' A numeric vector, matrix or data frame. Categorical variable should be transformed
#' into dummy variables.
#' @param CoY Optional, covariates to be adjusted for estimating the association
#' between latent cluster and the outcome. A numeric vector, matrix or data frame.
#' Categorical variable should be transformed into dummy variables.
#' @param family Distribution of outcome. For continuous outcome, use "normal";
#' for binary outcome, use "binary". Default is "normal".
#' @param K Number of latent clusters to be tuned. For lucid_model = "early", number of latent clusters (should be greater or equal than 2).
#' Either an integer or a vector of integer. If K is a vector, model selection
#' on K is performed. For lucid_model = "parallel",a list with vectors of integers or just integers, same length as Z, 
#' if the element itself is a vector, model selection on K is performed;
#' For lucid_model = "serial", a list, each element is either an integer or an list of integers, same length as Z,
#' if the smallest element (integer) itself is a vector, model selection on K is performed
#' @param Rho_G A scalar or a vector. This parameter is the LASSO penalty to regularize
#' exposure coefficients in the G-to-X model; \code{CoG} covariates are not
#' penalized. If it is a vector, \code{lucid} will call \code{tune_lucid} to
#' conduct model selection and variable selection. User can try penalties from 0
#' to 1. Penalty tuning is supported for all three integration strategies.
#' @param Rho_Z_Mu A scalar or a vector. This parameter is the LASSO penalty to
#' regularize cluster-specific means for omics data (Z). If it is a vector,
#' \code{lucid} will call \code{tune_lucid} to conduct model selection and
#' variable selection. User can try penalties from 1 to 100. Penalty tuning is
#' supported for all three integration strategies.
#' @param Rho_Z_Cov A scalar or a vector. This parameter is the graphical LASSO
#' penalty to estimate sparse cluster-specific variance-covariance matrices for omics
#' data (Z). If it is a vector, \code{lucid} will call \code{tune_lucid} to conduct
#' model selection and variable selection. User can try penalties from 0 to 1.
#' Penalty tuning is supported for all three integration strategies. For
#' "serial" it tunes stage 1's exposure penalty and every stage's omics
#' penalties; a later stage's "G" is the previous stage's cluster
#' probabilities rather than an exposure, so \code{Rho_G} is forced to 0
#' there.
#' @param verbose_tune A flag to print details of tuning process.
#' @param ... Other parameters passed to \code{estimate_lucid}, including
#' \code{outcome_penalty} (for \code{family = "binary"}, \code{"firth"}
#' fits the outcome model with Firth's penalized logistic regression
#' instead of plain \code{glm()} -- see \code{?estimate_lucid} for when
#' that matters). Do not pass \code{verbose} here -- \code{verbose_tune}
#' already controls verbosity during tuning.
#'
#' @return A fitted LUCID model of class \code{early_lucid},
#' \code{lucid_parallel} or \code{lucid_serial} -- the candidate with the lowest
#' BIC when \code{K} or any penalty is given as a vector, and otherwise simply
#' the single fitted model. The components are those documented in
#' \code{\link{estimate_lucid}}, with one addition:
#'
#' \describe{
#'   \item{selection}{Present for \strong{all three} integration strategies
#'   (it was "early" only before 3.3.0), whenever a non-zero penalty was
#'   requested. Records what the tuned penalties dropped, in the
#'   \emph{original} feature space, so \code{FALSE} marks a dropped
#'   feature: \code{selectG} (named over the input exposures),
#'   \code{selectG_layer} (per layer, for "parallel"), \code{selectZ}
#'   (a vector for "early", a list by layer for "parallel", a list by stage
#'   for "serial"), the corresponding \code{Gnames}/\code{Znames}, the
#'   tuned \code{Rho}, \code{degenerate_G}/\code{degenerate_Z} (with the
#'   per-block \code{degenerate_Z_blocks}, which names \emph{which} layer or
#'   stage was degenerate), \code{ceiling_G} (the largest \code{Rho_G} that
#'   would have retained an exposure, when one was needed),
#'   \code{TRUE} when nothing survived the penalty and the model was
#'   therefore refit on everything (which also raises a warning).
#'
#'   \code{selection} is what \code{\link{get_selected_G}} and
#'   \code{\link{get_selected_Z}} report. It is deliberately not the same
#'   as the model's own \code{select}, which after the refit describes the
#'   \emph{reduced} dimensions and is what \code{summary()} and the BIC
#'   index \code{res_Beta}/\code{res_Mu} with.}
#'   \item{Rho_fit}{The penalties the returned estimates were actually
#'   produced under -- all zero after a selection refit -- as distinct from
#'   \code{Rho}, which reports the penalties that were \emph{tuned}.
#'   \code{\link{boot_lucid}} reads \code{Rho_fit} to decide whether a fit
#'   is penalized.}
#' }
#'
#' @section Variable selection:
#' When any penalty is non-zero, \code{lucid} tunes over the grid, then refits
#' the winning model \strong{unpenalized on the surviving features} and
#' records what was dropped in \code{selection}. This applies to all three
#' integration strategies: before 3.3.0 only "early" did it, so a penalized
#' "parallel" or "serial" fit returned coefficients still shrunk towards zero.
#' The refit carries the tuned fit's \code{init_omic.data.model},
#' \code{init_impute}, \code{init_par}, \code{n_starts} and
#' \code{outcome_penalty} forward, so it differs from the tuned candidate only
#' in its penalty and its feature set.
#'
#' Two consequences worth knowing: \code{summary(fit)$BIC} is computed on the
#' refit's reduced dimensions and so need not equal the BIC that selected it
#' from the tuning table; and if no feature survives the penalty, the model is
#' refit on all of them and a warning is raised -- \code{selection} then
#' records \code{degenerate_G}/\code{degenerate_Z} rather than silently
#' reporting that nothing was dropped.
#'
#' @export
#'
#' @examples
#' \donttest{
#' # LUCID early integration (quick smoke example)
#' G <- sim_data$G[1:80, , drop = FALSE]
#' Z <- sim_data$Z[1:80, , drop = FALSE]
#' Y <- sim_data$Y_normal[1:80]
#' fit_early <- lucid(
#'   G = G, Z = Z, Y = Y,
#'   lucid_model = "early", family = "normal", K = 2,
#'   max_itr = 30, max_tot.itr = 60, seed = 1008
#' )
#'
#' # LUCID in parallel (two layers)
#' i <- 1008
#' set.seed(i)
#' G <- matrix(rnorm(240), nrow = 80)
#' Z1 <- matrix(rnorm(320), nrow = 80)
#' Z2 <- matrix(rnorm(320), nrow = 80)
#' Z <- list(Z1 = Z1, Z2 = Z2)
#' CoY <- matrix(rnorm(160), nrow = 80)
#' CoG <- matrix(rnorm(160), nrow = 80)
#' Y <- rnorm(80)
#' fit_parallel <- lucid(
#'   G = G, Z = Z, Y = Y, K = list(2, 2),
#'   CoG = CoG, CoY = CoY, lucid_model = "parallel",
#'   family = "normal", seed = i,
#'   max_itr = 30, max_tot.itr = 60
#' )
#'
#' # Variable selection now works the same way for all three strategies:
#' # tune over the penalty grid, refit unpenalized on the survivors, and
#' # report what was dropped in the ORIGINAL feature space.  A penalty that
#' # would leave a block with fewer than 2 features is reported as a degenerate
#' # selection and refit on the whole block, so pick one that still selects.
#' fit_parallel_sel <- lucid(
#'   G = G, Z = Z, Y = Y, K = list(2, 2), lucid_model = "parallel",
#'   family = "normal", Rho_Z_Mu = c(0, 6), seed = i,
#'   max_itr = 30, max_tot.itr = 60
#' )
#' get_selected_Z(fit_parallel_sel)
#' fit_parallel_sel$Rho      # the penalty that was tuned
#' fit_parallel_sel$Rho_fit  # the penalty the estimates were produced under
#'
#' fit_serial_sel <- lucid(
#'   G = G, Z = Z, Y = Y, K = list(2, 2), lucid_model = "serial",
#'   family = "normal", Rho_Z_Mu = c(0, 6), seed = i,
#'   max_itr = 30, max_tot.itr = 60
#' )
#' get_selected_Z(fit_serial_sel)
#' }
lucid <- function(G,
                  Z,
                  Y,
                  CoG = NULL,
                  CoY = NULL,
                  family = c("normal","binary"),
                  K = 2,
                  lucid_model = c("early", "parallel","serial"),
                  Rho_G = 0,
                  Rho_Z_Mu = 0,
                  Rho_Z_Cov = 0,
                  verbose_tune = FALSE,
                  ...) {
  family <- normalize_family_label(family)

  # check data format
  if(is.null(G)) {
    stop("Input data 'G' is missing")
  } else {
    if(!is.matrix(G)) {
      G <- as.matrix(G)
      if(!is.numeric(G)) {
        stop("Input data 'G' should be numeric; categorical variables should be transformed into dummies")
      }
    }
  }
  if(is.null(colnames(G))){
    Gnames <- paste0("G", 1:ncol(G))
  } else {
    Gnames <- colnames(G)
  }
  colnames(G) <- Gnames

  if(is.null(Y)) {
    stop("Input data 'Y' is missing")
  } else {
    if(!is.matrix(Y)) {
      Y <- as.matrix(Y)
      if(!is.numeric(Y)) {
        stop("Input data 'Y' should be numeric; binary outcome should be transformed them into dummies")
      }
      if(ncol(Y) > 1) {
        stop("Only continuous 'Y' or binary 'Y' is accepted")
      }
    }
  }
  if(is.null(colnames(Y))) {
    Ynames <- "outcome"
  } else {
    Ynames <- colnames(Y)
  }
  colnames(Y) <- Ynames
  check_complete_input(G, "G")
  check_complete_input(Y, "Y")
  check_complete_input(CoG, "CoG")
  check_complete_input(CoY, "CoY")
  if(is_binary_family(family)) {
    if(!(all(Y %in% c(0, 1)))) {
      stop("Binary outcome should be coded as 0 and 1")
    }
  }

  CoGnames <- NULL
  if(!is.null(CoG)) {
    if(!is.matrix(CoG)) {
      CoG <- as.matrix(CoG)
      if(!is.numeric(CoG)) {
        stop("Input data 'CoG' should be numeric; categroical variables should be transformed into dummies")
      }
    }
    if(is.null(colnames(CoG))) {
      CoGnames <- paste0("CoG", 1:ncol(CoG))
    } else {
      CoGnames <- colnames(CoG)
    }
    colnames(CoG) <- CoGnames
  }

  CoYnames <- NULL
  if(!is.null(CoY)) {
    if(!is.matrix(CoY)) {
      CoY <- as.matrix(CoY)
      if(!is.numeric(CoY)) {
        stop("Input data 'CoY' should be numeric; categorical variables should be transformed into dummies")
      }
    }
    if(is.null(colnames(CoY))) {
      CoYnames <- paste0("CoY", 1:ncol(CoY))
    } else {
      CoYnames <- colnames(CoY)
    }
    colnames(CoY) <- CoYnames
  }
  # check penalty terms
  check_Rho <- c(Rho_G, Rho_Z_Mu, Rho_Z_Cov)
  if(is.numeric(check_Rho)) {
    if(min(check_Rho) < 0) {
      stop("All penalties (Rho_G, Rho_Z_Mu and Rho_Z_Cov) should be greater than or equal to 0")
    }
  }

  # Whether the GRID contains a positive penalty anywhere -- i.e. whether
  # selection is being asked for at all.  These used to be computed inside the
  # early branch only, which is why the parallel and serial branches never ran
  # the select -> refit step.
  flag_select_G <- max(Rho_G) > 0
  flag_select_Z <- max(c(Rho_Z_Mu, Rho_Z_Cov)) > 0

  # Check the omics data is estimable BEFORE tuning, so a structural data
  # problem (a feature with no observed value anywhere) reports itself instead
  # of surfacing as every grid candidate failing and being reported as
  # "LUCID model fails to converge given current tuning parameters".
  # Handles the matrix, list and nested-list shapes Z takes across strategies.
  check_omics_estimable(Z, "Z")

  if (match.arg(lucid_model) == "early"){
  ########LUCID early########
  if(is.null(Z)) {
    stop("Input data 'Z' is missing")
  } else {
    if(!is.matrix(Z)) {
      Z <- as.matrix(Z)
      if(!is.numeric(Z)) {
        stop("Input data 'Z' should be numeric")
      }
    }
  }
  if(is.null(colnames(Z))){
    Znames <- paste0("Z", 1:ncol(Z))
  } else {
    Znames <- colnames(Z)
  }

  # check K
  K <- as.integer(K)
  if(min(K) < 2) {
    stop("K should be integers greater than or equal to 2")
  }

  # tune lucid model
  if(verbose_tune) {
    res_tune <- tune_lucid(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
                           family = family, K = K, lucid_model = "early",
                           Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov, verbose_tune = TRUE,
                           ...)
  } else {
    invisible(capture.output(res_tune <- tune_lucid(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
                                                    family = family, K = K, lucid_model = "early",
                                                    Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov, verbose_tune = FALSE,
                                                    ...)))
  }

  best_model <- res_tune$best_model

  # Selection -> unpenalized refit -> $selection record.  Shared with the
  # parallel and serial branches via refit_on_selected(); see R/selection_refit.R
  # for why the refit must be unpenalized and why $Rho_fit exists.
  if(flag_select_G | flag_select_Z) {
    Rho_tuned <- best_model$Rho
    Rho_tuned_is_zero <- isTRUE(all.equal(unlist(unname(Rho_tuned)),
                                          rep(0, length(unlist(Rho_tuned))))) &&
      length(unlist(Rho_tuned)) > 0
    all_selected <- all(.sel_mask(best_model$select$selectG, ncol(G))) &&
      all(.sel_mask(best_model$select$selectZ, ncol(Z)))
    if (Rho_tuned_is_zero && all_selected) {
      # The BIC-winning candidate kept every feature AND was itself fit at
      # Rho = 0, so the refit would reproduce it exactly.  Skip the duplicate
      # EM run, but still record the (empty) selection for a uniform API.
      best_model$selection <- build_selection_record(best_model, "early",
                                                     Gnames, Znames, Rho_tuned)
      best_model$Rho_fit <- list(Rho_G = 0, Rho_Z_Mu = 0, Rho_Z_Cov = 0)
    } else {
      best_model <- refit_on_selected(
        model = best_model, lucid_model = "early",
        G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY, family = family,
        Gnames = Gnames, Znames = Znames, Rho_tuned = Rho_tuned,
        verbose_tune = verbose_tune, dots = list(...)
      )
    }
  } else {
    best_model$Rho_fit <- best_model$Rho
  }
  
  if(verbose_tune){
    cat("The best LUCID Early Integration model among all the candidate models is extracted!  \n \n")
  }
  return(best_model)

  }else if (match.arg(lucid_model) == "parallel"){
    ###LUCID in parallel#######
    if(!is.list(K)) {
      stop("For using lucid() for LUCID in parallel, K should be a list!")
    } 
    
    ##check data format ==== special for Z  under parallel
    if(is.null(Z)) {
      stop("Input data 'Z' is missing")
    }
    if(!is.list(Z)) {
      stop("Input data 'Z' should be a list for LUCID in Parallel!")
    } else {
      for(i in 1:length(Z)) {
        if(!is.matrix(Z[[i]])) {
          Z[[i]] <- as.matrix(Z[[i]])
          if(!is.numeric(Z[[i]])) {
            stop("Input data 'Z' should be numeric")
          }
        }
      }}

    Znames <- vector("list", length(Z))
    for(i in 1:length(Z)) {
      if(is.null(colnames(Z[[i]]))){
        Znames[[i]] <- paste0("Z_", i, "_", 1:ncol(Z[[i]]))
      } else {
        Znames[[i]] <- colnames(Z[[i]])
      }}
    names(Znames) <- if (is.null(names(Z))) paste0("Layer", seq_along(Z)) else names(Z)

    # tune lucid in parallel model
    if(verbose_tune) {
      res_tune <- tune_lucid(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
                             family = family, K = K, lucid_model = "parallel",
                             Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov,verbose_tune = TRUE,
                             ...)
    } else {

      invisible(capture.output(res_tune <- tune_lucid(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
                                                      family = family, K = K, lucid_model = "parallel",
                                                      Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov,verbose_tune = FALSE,
                                                      ...)))
    }

    best_model <- res_tune$model_opt

    # Same select -> unpenalized refit -> $selection contract as the early
    # branch.  Before 3.3.0 this branch returned the penalized candidate
    # directly, so a user reading coefficients off a penalized parallel fit was
    # reading shrunken estimates with no record of what had been dropped.
    if(flag_select_G | flag_select_Z) {
      best_model <- refit_on_selected(
        model = best_model, lucid_model = "parallel",
        G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY, family = family,
        Gnames = Gnames, Znames = Znames,
        # The WINNING candidate's own penalties, not the whole input grid --
        # $Rho must report the penalty that produced this selection.
        Rho_tuned = best_model$Rho,
        verbose_tune = verbose_tune, dots = list(...)
      )
    } else {
      best_model$Rho_fit <- best_model$Rho
    }
    if(verbose_tune){
      cat("The best LUCID in Parallel model among all the candidate models is extracted!  \n \n")
    }
    return(best_model)

  }else if (match.arg(lucid_model) == "serial"){
    ######LUCID in serial######
    if(!is.list(K)) {
      stop("For using lucid() for LUCID in serial, K should be a list!")
    } 
    
    if(is.null(Z)) {
      stop("Input data 'Z' is missing")
    }
    if(!is.list(Z)) {
      stop("Input data 'Z' should be a list for LUCID in Serial!")
    }
    if(length(Z) != length(K)) {
      stop("Z and K should be two lists of the same length for LUCID in Serial!")
    }

    validate_serial_shape <- function(z_block, k_block, block_id = "root") {
      if (is.list(k_block)) {
        if (!is.list(z_block)) {
          stop(paste0("For LUCID in Serial, nested K at ", block_id,
                      " requires nested Z list with matching structure."))
        }
        if (length(z_block) != length(k_block)) {
          stop(paste0("For LUCID in Serial, nested Z length must equal nested K length at ",
                      block_id, "."))
        }
        for (j in seq_along(k_block)) {
          validate_serial_shape(z_block[[j]], k_block[[j]],
                                block_id = paste0(block_id, ".", j))
        }
      } else {
        if (!is.numeric(k_block) || length(k_block) < 1 || any(is.na(k_block)) ||
            any(k_block < 2)) {
          stop(paste0("For LUCID in Serial, K entries must be >=2 at ", block_id, "."))
        }
        z_mat <- as.matrix(z_block)
        if (!is.numeric(z_mat)) {
          stop(paste0("For LUCID in Serial, terminal Z blocks must be numeric at ",
                      block_id, "."))
        }
      }
    }
    for(i in seq_along(K)) {
      validate_serial_shape(Z[[i]], K[[i]], block_id = paste0("stage", i))
    }

    # tune lucid in Serial model
    if(verbose_tune) {
      res_tune <- tune_lucid(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
                             family = family, K = K, lucid_model = "serial",
                             Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov, verbose_tune = TRUE,
                             ...)
    } else {

      invisible(capture.output(res_tune <- tune_lucid(G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY,
                                                      family = family, K = K, lucid_model = "serial",
                                                      Rho_G = Rho_G, Rho_Z_Mu = Rho_Z_Mu, Rho_Z_Cov = Rho_Z_Cov, verbose_tune = FALSE,
                                                      ...)))
    }

    best_model <- res_tune$model_opt

    # Same select -> unpenalized refit -> $selection contract as the other two
    # branches.  Stage 1 owns the only real exposure selection (every later
    # stage's "G" is the previous stage's cluster probabilities, where Rho_G is
    # forced to 0); every stage owns a real omics selection.
    if(flag_select_G | flag_select_Z) {
      Znames_serial <- serial_Znames(Z)
      best_model <- refit_on_selected(
        model = best_model, lucid_model = "serial",
        G = G, Z = Z, Y = Y, CoG = CoG, CoY = CoY, family = family,
        Gnames = Gnames, Znames = Znames_serial,
        # See the parallel branch: the winning candidate's own penalties.
        Rho_tuned = best_model$Rho,
        verbose_tune = verbose_tune, dots = list(...)
      )
    } else {
      best_model$Rho_fit <- best_model$Rho
    }
    if(verbose_tune){
      cat("The best LUCID in Serial model among all the candidate models is extracted!  \n \n")
    }
    return(best_model)

  }
}
