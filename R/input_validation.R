# General-purpose input validation and outcome-family labeling helpers used
# across the fitting, tuning, bootstrap and prediction entry points. Neither
# concern is specific to numerical stability (see `stability_utils.R`) or to
# any one model type.

#' Reject a non-omics input that contains missing or non-finite values
#'
#' Only the omics data may contain missing values -- that is what the
#' incomplete-omics extension models. Exposures, outcome and covariates must
#' be complete: a missing value there is not handled anywhere downstream, and
#' the symptom is not an error but a fit that either runs for a very long
#' time or returns badly wrong estimates with nothing in the output to
#' indicate it.
#'
#' @param x The input to check (matrix, vector, or \code{NULL}).
#' @param name Human-readable name of \code{x}, used in the error message.
#' @return Invisibly \code{NULL} if \code{x} is \code{NULL} or fully valid;
#'   otherwise raises an error naming the problem.
#' @noRd
check_complete_input <- function(x, name) {
  if (is.null(x)) return(invisible(NULL))
  if (anyNA(x)) {
    n <- sum(is.na(x))
    stop(name, " contains ", n, " missing value", if (n > 1) "s" else "",
         ". Only the omics data Z may contain NA; ",
         name, " must be complete. Remove or impute these observations first.",
         call. = FALSE)
  }
  if (is.numeric(x) && any(is.infinite(x))) {
    stop(name, " contains non-finite values (Inf or -Inf).", call. = FALSE)
  }
  invisible(NULL)
}

#' Reject omics data a cluster model cannot be estimated from
#'
#' Missing omics values are the point of the incomplete-omics extension, but
#' two degenerate cases cannot be fitted at all and must be caught here rather
#' than deep inside the EM loop:
#'
#' \itemize{
#'   \item a feature with no observed value in any row -- the LOD initializer
#'     deliberately leaves such a column \code{NA} (there is no observed
#'     minimum to halve), \code{check_na()} only warns above 50\% missing, and
#'     \code{mclust} then receives \code{NA} and fails with
#'     "missing value where TRUE/FALSE needed", which \code{tune_lucid()} wraps
#'     as "LUCID model fails to converge given current tuning parameters" --
#'     pointing the user at the penalty grid instead of at their data;
#'   \item a row-space with no complete-enough observations to initialize from.
#' }
#'
#' @param Z A matrix, or a (possibly nested) list of matrices.
#' @param label Context for the error message, e.g. "Z" or "Z layer 2".
#' @return Invisibly \code{NULL}, or an error naming the offending columns.
#' @noRd
check_omics_estimable <- function(Z, label = "Z") {
  if (is.null(Z)) return(invisible(NULL))
  # A data.frame IS a list, so it has to be tested first: recursing into it
  # would treat each of its columns as a separate one-feature omics block.
  if (is.data.frame(Z)) {
    Z <- as.matrix(Z)
  }
  if (is.list(Z)) {
    nms <- names(Z)
    for (i in seq_along(Z)) {
      sub_label <- if (!is.null(nms) && nzchar(nms[i])) {
        paste0(label, " layer '", nms[i], "'")
      } else {
        paste0(label, " layer ", i)
      }
      check_omics_estimable(Z[[i]], sub_label)
    }
    return(invisible(NULL))
  }
  Zm <- as.matrix(Z)
  if (ncol(Zm) == 0L || nrow(Zm) == 0L) {
    stop(label, " has no ", if (ncol(Zm) == 0L) "columns" else "rows", ".",
         call. = FALSE)
  }
  if (ncol(Zm) < 2L) {
    # LUCID clusters an omics PROFILE, so a block has to be a dataset: with a
    # single feature there is no multivariate structure to cluster on, mclust
    # switches to its univariate representation, and the EM would fail several
    # iterations later with an opaque shape error.  Rejecting it here names the
    # block instead.
    stop(label, " has only ", ncol(Zm), " feature. An omics block must be a ",
         "dataset of at least 2 features for its cluster means and covariance ",
         "to be estimable. Supply the full omics block, or drop this layer.",
         call. = FALSE)
  }
  all_na <- colSums(!is.na(Zm)) == 0L
  if (any(all_na)) {
    nm <- colnames(Zm)
    who <- if (is.null(nm)) paste0("column ", which(all_na)) else nm[all_na]
    stop(label, ": ", sum(all_na), " omics feature",
         if (sum(all_na) > 1) "s have " else " has ",
         "no observed value in any row (", paste(who, collapse = ", "),
         "). A cluster mean and covariance cannot be estimated for it. Drop ",
         "these features before fitting.", call. = FALSE)
  }
  if (all(rowSums(!is.na(Zm)) == 0L)) {
    stop(label, ": every row is entirely missing, so there is no omics ",
         "information to cluster on.", call. = FALSE)
  }
  invisible(NULL)
}


#' Normalize an outcome-family label to "normal" or "binary"
#'
#' Canonical external labels are "normal"/"binary"; "gaussian"/"binomial"
#' are accepted as aliases for backward compatibility.
#'
#' @param family Character, length 1 (or a vector, of which only the first
#'   element is used): one of "normal", "binary", "gaussian", "binomial".
#' @return "normal" or "binary".
#' @noRd
normalize_family_label <- function(family) {
  f <- tolower(as.character(family[[1]]))
  if (f %in% c("normal", "gaussian")) return("normal")
  if (f %in% c("binary", "binomial")) return("binary")
  stop("Unsupported family: ", family, ". Use one of normal/binary (gaussian/binomial supported as aliases).")
}

#' Is this outcome family normal?
#'
#' @param family A family label accepted by \code{normalize_family_label}.
#' @return Logical.
#' @noRd
is_normal_family <- function(family) {
  normalize_family_label(family) == "normal"
}

#' Is this outcome family binary?
#'
#' @param family A family label accepted by \code{normalize_family_label}.
#' @return Logical.
#' @noRd
is_binary_family <- function(family) {
  normalize_family_label(family) == "binary"
}

#' Translate a family label to the name the parallel model's GLM code expects
#'
#' The parallel model's outcome fitting goes through \code{glm()}-style family
#' names ("gaussian"/"binomial") rather than the package's own "normal"/
#' "binary" labels.
#'
#' @param family A family label accepted by \code{normalize_family_label}.
#' @return "gaussian" or "binomial".
#' @noRd
to_parallel_family <- function(family) {
  if (is_normal_family(family)) "gaussian" else "binomial"
}

#' Resolve the outcome-model method
#'
#' "auto" means "pip" (regression of Y on the posterior cluster
#' probabilities) when the clusters are estimated without the outcome
#' (\code{useY = FALSE}), and "weighted" (the EM's responsibility-weighted
#' outcome M-step) when \code{useY = TRUE}.
#'
#' @param outcome_method "auto", "pip" or "weighted" (or the unevaluated
#'   default vector).
#' @param useY Whether the outcome enters the EM.
#' @return "pip" or "weighted".
#' @noRd
resolve_outcome_method <- function(outcome_method, useY) {
  outcome_method <- match.arg(outcome_method[1], c("auto", "pip", "weighted"))
  if (outcome_method == "auto") {
    outcome_method <- if (isTRUE(useY)) "weighted" else "pip"
  }
  if (outcome_method == "pip" && isTRUE(useY)) {
    stop("outcome_method = \"pip\" is only defined for useY = FALSE; with ",
         "useY = TRUE the outcome model is part of the EM (use \"weighted\" ",
         "or \"auto\").", call. = FALSE)
  }
  outcome_method
}

#' Validate the ridge penalty on the cluster-assignment coefficients
#'
#' @param Beta_ridge A single non-negative number.
#' @return \code{Beta_ridge} as a double.
#' @noRd
check_beta_ridge <- function(Beta_ridge) {
  if (is.null(Beta_ridge)) return(0)
  if (!is.numeric(Beta_ridge) || length(Beta_ridge) != 1L ||
      !is.finite(Beta_ridge) || Beta_ridge < 0) {
    stop("'Beta_ridge' should be a single non-negative number", call. = FALSE)
  }
  as.numeric(Beta_ridge)
}

#' Can a fitted model warm-start an early-integration fit?
#'
#' @param init_model Candidate model.
#' @param K Number of clusters.
#' @param n_beta_col Expected number of columns of \code{res_Beta}
#'   (intercept + exposures + CoG).
#' @param dimZ Number of omics features.
#' @return \code{TRUE} if shapes match.
#' @noRd
warm_start_ok_early <- function(init_model, K, n_beta_col, dimZ) {
  if (is.null(init_model) || !inherits(init_model, "early_lucid")) return(FALSE)
  b <- init_model$res_Beta
  m <- init_model$res_Mu
  s <- init_model$res_Sigma
  ok <- is.matrix(b) && identical(dim(b), c(as.integer(K), as.integer(n_beta_col))) &&
    is.matrix(m) && identical(dim(m), c(as.integer(K), as.integer(dimZ))) &&
    !is.null(s)
  isTRUE(ok) && all(is.finite(b)) && all(is.finite(m))
}

#' Can a fitted model warm-start a parallel fit?
#'
#' @param init_model Candidate model.
#' @param K Per-layer cluster counts.
#' @param n_beta_col Expected number of columns of each layer's Beta
#'   (intercept + exposures + CoG).
#' @param nZ Per-layer number of omics features.
#' @return \code{TRUE} if shapes match.
#' @noRd
warm_start_ok_parallel <- function(init_model, K, n_beta_col, nZ) {
  if (is.null(init_model) || !inherits(init_model, "lucid_parallel")) return(FALSE)
  B <- init_model$res_Beta$Beta
  M <- init_model$res_Mu
  S <- init_model$res_Sigma
  if (!is.list(B) || !is.list(M) || !is.list(S) ||
      length(B) != length(K) || length(M) != length(K) || length(S) != length(K)) {
    return(FALSE)
  }
  all(vapply(seq_along(K), function(i) {
    b <- as.matrix(B[[i]])
    m <- as.matrix(M[[i]])
    s <- S[[i]]
    identical(dim(b), c(as.integer(K[i] - 1L), as.integer(n_beta_col))) &&
      identical(dim(m), c(as.integer(K[i]), as.integer(nZ[i]))) &&
      length(dim(s)) == 3L && dim(s)[3] == K[i] && dim(s)[1] == nZ[i] &&
      all(is.finite(b)) && all(is.finite(m))
  }, logical(1)))
}

#' Initial imputation of sporadically missing omics via mclust/mix
#'
#' \code{mclust::imputeData()} needs the \code{mix} package, which is archived
#' on CRAN (and therefore not declared as a dependency). A missing \code{mix}
#' surfaces as an informative error instead of mclust's own message.
#'
#' @param Z Omics matrix with missing values.
#' @param seed Seed passed to \code{mclust::imputeData()}.
#' @return The imputed matrix.
#' @noRd
mix_impute <- function(Z, seed) {
  tryCatch(mclust::imputeData(Z, seed = seed), error = function(e) {
    stop("init_impute = \"mix\" failed (", conditionMessage(e), "). It needs ",
         "the 'mix' package, which is archived on CRAN; install it manually ",
         "(e.g. from the CRAN Archive) or use init_impute = \"lod\" instead.",
         call. = FALSE)
  })
}
