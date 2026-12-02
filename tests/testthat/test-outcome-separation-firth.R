# Regression tests for the small-N/binary-outcome separation investigation:
#  - estimate_lucid() warns once, clearly, when a cluster's outcome
#    coefficient is extreme (the signature of (quasi-)complete separation
#    between cluster membership and a binary Y), for both early and
#    parallel models. Confirmed empirically that this can NOT be relied on
#    via glm()'s own "did not converge"/"fitted probabilities numerically 0
#    or 1" warnings, which do not reliably fire in this regime under the
#    soft, continuous cluster-responsibility weights LUCID's outcome M-step
#    uses -- so the check is on coefficient magnitude directly.
#  - fit_early_outcome()/fit_parallel_outcome() now use the same
#    glm.control(maxit = 100) (previously early used R's implicit default,
#    25).
#  - outcome_penalty = "firth" (Firth's penalized-likelihood logistic
#    regression) is available as an opt-in alternative for family =
#    "binary", producing finite, shrunk coefficients under separation
#    instead of just a louder warning, in early, parallel, and serial
#    models, and is correctly rejected for family = "normal".
#  - Default behavior (outcome_penalty = "none", the default) is byte-for-
#    byte unchanged by this work.

test_that(".flag_binary_outcome_separation flags only cluster-effect coefficients past threshold", {
  coef <- c("(Intercept)" = 2, "LC2" = 15, "LC3" = -3, "age" = 20)
  expect_true(LUCIDus:::.flag_binary_outcome_separation(coef, "^LC[0-9]+$"))
  # the "age" covariate is 20 in magnitude but not a cluster effect -- must
  # not be flagged by a pattern that only matches "^LC[0-9]+$"
  coef2 <- c("(Intercept)" = 2, "LC2" = 3, "age" = 20)
  expect_false(LUCIDus:::.flag_binary_outcome_separation(coef2, "^LC[0-9]+$"))
  expect_false(LUCIDus:::.flag_binary_outcome_separation(numeric(0), "^LC[0-9]+$"))
  expect_false(LUCIDus:::.flag_binary_outcome_separation(c(a = 1, b = 2), "^LC[0-9]+$"))
})

test_that(".fit_weighted_binary dispatches to glm or logistf and both support coef()", {
  skip_if_not_installed("logistf")
  n <- 20
  dat <- data.frame(Y = rep(c(0, 1), each = n / 2),
                    state = factor(rep(c(1, 2), each = n / 2)))
  w <- rep(1, n)
  form <- stats::reformulate("state", response = "Y")
  fit_none <- LUCIDus:::.fit_weighted_binary(form, dat, w, "none")
  fit_firth <- LUCIDus:::.fit_weighted_binary(form, dat, w, "firth")
  expect_s3_class(fit_none, "glm")
  expect_s3_class(fit_firth, "logistf")
  expect_true(all(is.finite(stats::coef(fit_none))))
  expect_true(all(is.finite(stats::coef(fit_firth))))
})

# ---------------------------------------------------------------- heavier: ----
skip_on_cran()

mk_separating <- function(seed = 2026, n = 40) {
  set.seed(seed)
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- matrix(rnorm(n * 4), n, 4)
  grp <- rep(c(0, 1), each = n / 2)
  Z[, 1] <- Z[, 1] + 6 * grp
  Y <- grp
  Y[sample(n, 1)] <- 1 - Y[sample(n, 1)]
  list(G = G, Z = Z, Y = matrix(Y, ncol = 1))
}

test_that("estimate_lucid() warns once on separation, for early and parallel, with outcome_penalty = 'none'", {
  d <- mk_separating()
  expect_warning(
    fit_e <- suppressMessages(estimate_lucid(
      G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early", family = "binary",
      K = 2, seed = 1, max_itr = 40, max_tot.itr = 80, tol = 1e-4
    )),
    "quasi-.complete separation"
  )
  expect_true(any(abs(fit_e$res_Gamma$beta[grepl("^LC", names(fit_e$res_Gamma$beta))]) > 10))

  expect_warning(
    fit_p <- suppressMessages(estimate_lucid(
      G = d$G, Z = list(d$Z[, 1:2], d$Z[, 3:4]), Y = d$Y, lucid_model = "parallel",
      family = "binary", K = c(2, 2), seed = 1, max_itr = 40, max_tot.itr = 80, tol = 1e-4
    )),
    "quasi-.complete separation"
  )
  pc <- LUCIDus:::parallel_delta_coef(fit_p$res_Gamma$Gamma)
  expect_true(any(abs(pc[grepl("_LC[0-9]+$", names(pc))]) > 10))
})

test_that("estimate_lucid() does NOT warn on a well-behaved (non-separating) binary fit", {
  set.seed(3)
  n <- 100
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- matrix(rnorm(n * 4), n, 4)
  Y <- matrix(rbinom(n, 1, 0.5), ncol = 1)
  expect_no_warning <- tryCatch({
    withCallingHandlers(
      estimate_lucid(G = G, Z = Z, Y = Y, lucid_model = "early", family = "binary",
                     K = 2, seed = 1, max_itr = 40, max_tot.itr = 80, tol = 1e-4),
      warning = function(w) {
        if (grepl("separation", conditionMessage(w))) {
          fail(paste("unexpected separation warning:", conditionMessage(w)))
        }
        invokeRestart("muffleWarning")
      }
    )
  }, error = function(e) e)
  expect_false(inherits(expect_no_warning, "error"))
})

test_that("outcome_penalty = 'firth' produces finite, shrunk coefficients and no separation warning", {
  skip_if_not_installed("logistf")
  d <- mk_separating()

  fit_firth <- suppressMessages(estimate_lucid(
    G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early", family = "binary",
    K = 2, seed = 1, max_itr = 40, max_tot.itr = 80, tol = 1e-4,
    outcome_penalty = "firth"
  ))
  expect_equal(fit_firth$outcome_penalty, "firth")
  beta <- fit_firth$res_Gamma$beta
  expect_true(all(is.finite(beta)))
  lc <- beta[grepl("^LC[0-9]+$", names(beta))]
  expect_true(all(abs(lc) < 10),
              info = "Firth should keep cluster-effect coefficients well below the separation threshold")

  fit_firth_parallel <- suppressMessages(estimate_lucid(
    G = d$G, Z = list(d$Z[, 1:2], d$Z[, 3:4]), Y = d$Y, lucid_model = "parallel",
    family = "binary", K = c(2, 2), seed = 1, max_itr = 40, max_tot.itr = 80, tol = 1e-4,
    outcome_penalty = "firth"
  ))
  pc <- LUCIDus:::parallel_delta_coef(fit_firth_parallel$res_Gamma$Gamma)
  expect_true(all(is.finite(pc)))
})

test_that("outcome_penalty = 'firth' is rejected for family = 'normal'", {
  set.seed(4)
  n <- 40
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- matrix(rnorm(n * 4), n, 4)
  Y <- matrix(rnorm(n), ncol = 1)
  expect_error(
    estimate_lucid(G = G, Z = Z, Y = Y, lucid_model = "early", family = "normal",
                   K = 2, seed = 1, max_itr = 5, max_tot.itr = 10,
                   outcome_penalty = "firth"),
    "no separation to correct for"
  )
})

test_that("outcome_penalty = 'firth' is accepted for a serial model's final stage", {
  skip_if_not_installed("logistf")
  set.seed(21)
  n <- 100
  xt <- rbinom(n, 1, 0.5)
  G <- cbind(g1 = (xt - 0.5) * 1.3 + rnorm(n, sd = 0.7), g2 = rnorm(n))
  Z1 <- matrix(rnorm(n * 4), n, 4); Z1[, 1] <- Z1[, 1] + 3 * xt
  Z2 <- matrix(rnorm(n * 4), n, 4)
  Y <- as.integer((0.2 + 1.5 * xt + rnorm(n)) > 0)

  fit <- suppressMessages(estimate_lucid(
    G = G, Z = list(Z1, Z2), Y = matrix(Y, ncol = 1), lucid_model = "serial",
    K = list(2, 2), family = "binary", seed = 1, max_itr = 30, max_tot.itr = 60,
    tol = 1e-3, outcome_penalty = "firth"
  ))
  expect_equal(fit$outcome_penalty, "firth")
  expect_true(all(is.finite(fit$res_Gamma$beta)))
})

test_that("default outcome_penalty = 'none' is byte-for-byte unchanged from an explicit 'none'", {
  set.seed(99)
  n <- 150
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- matrix(rnorm(n * 4), n, 4)
  Y <- matrix(rbinom(n, 1, 0.5), ncol = 1)
  fit_default <- suppressWarnings(suppressMessages(estimate_lucid(
    G = G, Z = Z, Y = Y, lucid_model = "early", family = "binary",
    K = 2, seed = 7, max_itr = 30, max_tot.itr = 60, tol = 1e-4
  )))
  fit_explicit <- suppressWarnings(suppressMessages(estimate_lucid(
    G = G, Z = Z, Y = Y, lucid_model = "early", family = "binary",
    K = 2, seed = 7, max_itr = 30, max_tot.itr = 60, tol = 1e-4,
    outcome_penalty = "none"
  )))
  expect_identical(fit_default$res_Beta, fit_explicit$res_Beta)
  expect_identical(fit_default$likelihood, fit_explicit$likelihood)
})

test_that("boot_lucid() forwards outcome_penalty to its refits", {
  skip_if_not_installed("logistf")
  d <- mk_separating(seed = 55, n = 60)
  fit <- suppressMessages(estimate_lucid(
    G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early", family = "binary",
    K = 2, seed = 1, max_itr = 30, max_tot.itr = 60, tol = 1e-3,
    outcome_penalty = "firth"
  ))
  expect_equal(fit$outcome_penalty, "firth")
  set.seed(3)
  b <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = fit, R = 10)
  ))
  # A sanity bound: with outcome_penalty correctly forwarded, replicate
  # coefficients should stay in a much saner range than plain glm() gives
  # under separation (which routinely produces |coef| > 1e3 on data like
  # this). This does not independently re-verify the M-step's own dispatch
  # (already covered above); it's a coarse check that the option actually
  # reaches boot_lucid()'s internal refits rather than silently reverting
  # to "none" there.
  t <- b$bootstrap$t
  finite_t <- t[is.finite(t)]
  expect_gt(length(finite_t), 0)
  expect_lt(max(abs(finite_t)), 100)
})
