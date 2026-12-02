# Heavy: fits multiple LUCID models; runs locally and in CI, not on CRAN.
skip_on_cran()

# Tier 1: analytic checks of every estimating equation against independent
# oracles in helper-oracle.R.  No EM run to convergence, so these are fast.

test_that("Eq 2: reported log-likelihood equals the observed-data likelihood", {
  d <- sim_lucid("early", N = 300, K = 2, P = 2, M = 4, family = "normal", seed = 21)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  orc <- o_estep_early(d$G, d$Z, d$Y, fit$res_Beta, fit$res_Mu,
                       simplify2array(fit$res_Sigma),
                       fit$res_Gamma$cluster_effect, fit$res_Gamma$sigma,
                       "normal", TRUE)
  expect_equal(fit$likelihood, orc$loglik, tolerance = 1e-6)
})

test_that("Eqs 3/4: responsibilities equal the oracle posterior", {
  d <- sim_lucid("early", N = 300, K = 2, M = 4, family = "normal", seed = 22)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  orc <- o_estep_early(d$G, d$Z, d$Y, fit$res_Beta, fit$res_Mu,
                       simplify2array(fit$res_Sigma),
                       fit$res_Gamma$cluster_effect, fit$res_Gamma$sigma,
                       "normal", TRUE)
  expect_equal(unname(fit$inclusion.p), unname(orc$r), tolerance = 1e-6)
  expect_posterior_valid(fit$inclusion.p)
})

test_that("Eqs 6/7: mu and Sigma are responsibility-weighted moments", {
  d <- sim_lucid("early", N = 400, K = 2, M = 4, family = "normal", seed = 23)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  r <- fit$inclusion.p
  mu_oracle <- (t(r) %*% d$Z) / colSums(r)
  expect_equal(unname(fit$res_Mu), unname(mu_oracle), tolerance = 1e-3)

  # VVV is the unconstrained model, so Eq 7 holds exactly
  for (k in 1:2) {
    S <- crossprod(sweep(d$Z, 2, fit$res_Mu[k, ]) * sqrt(r[, k])) / sum(r[, k])
    expect_equal(unname(fit$res_Sigma[[k]]), unname(S), tolerance = 1e-2)
  }
})

test_that("Eqs 8/10: gamma and sigma are responsibility-weighted outcome moments", {
  d <- sim_lucid("early", N = 400, K = 2, M = 4, family = "normal", seed = 24)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  r <- fit$inclusion.p; y <- as.numeric(d$Y)
  lev <- colSums(r * y) / colSums(r)
  sdv <- sqrt(colSums(r * sapply(lev, function(m) (y - m)^2)) / colSums(r))
  expect_equal(as.numeric(fit$res_Gamma$cluster_effect), as.numeric(lev), tolerance = 1e-3)
  expect_equal(as.numeric(fit$res_Gamma$sigma), as.numeric(sdv), tolerance = 1e-3)
})

test_that("Eq 12: unsupervised responsibilities ignore Y", {
  d <- sim_lucid("early", N = 300, K = 2, M = 4, family = "normal", seed = 25)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, useY = FALSE,
                                init_omic.data.model = "VVV"))
  orc <- o_estep_early(d$G, d$Z, d$Y, fit$res_Beta, fit$res_Mu,
                       simplify2array(fit$res_Sigma), NULL, NULL,
                       "normal", useY = FALSE)
  expect_equal(unname(fit$inclusion.p), unname(orc$r), tolerance = 1e-6)
})

test_that("Eq 13: unpenalized BIC matches the parameter count formula", {
  d <- sim_lucid("early", N = 300, K = 2, P = 2, M = 4, family = "normal", seed = 26)
  for (fam in c("normal", "binary")) {
    Y <- if (fam == "normal") d$Y else matrix(as.numeric(d$Y > mean(d$Y)), ncol = 1)
    for (K in c(2, 3)) {
      fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = Y, lucid_model = "early",
                                    family = fam, K = K, init_omic.data.model = "VVV"))
      s <- summary(fit, auto_print = FALSE)
      expect_equal(s$model_fit$n_parameters,
                   o_npars_early(ncol(d$G), ncol(d$Z), K, fam),
                   info = paste(fam, "K =", K))
      expect_equal(s$BIC, o_bic(fit$likelihood, s$model_fit$n_parameters, nrow(d$G)))
    }
  }
})

test_that("Eq 18: penalized BIC subtracts one per deselected variable", {
  d <- sim_lucid("early", N = 400, K = 2, P = 2, M = 4, family = "normal", seed = 27)
  Gn <- cbind(d$G, matrix(stats::rnorm(400 * 4), 400, 4))
  colnames(Gn) <- c(colnames(d$G), paste0("null", 1:4))
  fit <- suppressMessages(lucid(G = Gn, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, Rho_G = 0.05, seed = 5))
  s <- summary(fit, auto_print = FALSE)
  DG <- sum(!fit$select$selectG); DZ <- sum(!fit$select$selectZ)
  expect_equal(s$model_fit$n_parameters,
               o_npars_early(length(fit$select$selectG), ncol(fit$Z), fit$K,
                             "normal", DG = DG, DZ = DZ))
})

test_that("Eq 21: predicted cluster is the argmax of the posterior, on 1..K", {
  d <- sim_lucid("early", N = 300, K = 3, M = 4, family = "normal", seed = 28)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 3, init_omic.data.model = "VVV"))
  p <- predict_lucid(model = fit, G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early")
  expect_equal(p$pred.x, as.numeric(max.col(p$inclusion.p)))
  expect_true(all(p$pred.x %in% seq_len(fit$K)))
  expect_posterior_valid(p$inclusion.p)
})

test_that("Eq 17: the I-step closed form matches the oracle and is a maximizer", {
  set.seed(31)
  M <- 4; K <- 2
  mu <- sim_default_mu(K, M, sep = 1.2)
  sigma <- array(0, dim = c(M, M, K))
  for (k in 1:K) {
    A <- matrix(stats::rnorm(M * M), M)
    sigma[, , k] <- crossprod(A) / M + diag(0.5, M)
  }
  obs <- as.numeric(sim_rmvnorm(1, mu[1, ], sigma[, , 1]))
  obs[c(2, 4)] <- NA
  r <- c(0.3, 0.7)

  pkg <- fill_data(obs = obs, mu = t(mu), sigma = sigma, p = r,
                   index = !is.na(obs), lucid_model = "early")
  orc <- o_istep_row(obs, mu, sigma, r)
  expect_equal(as.numeric(pkg), as.numeric(orc), tolerance = 1e-8)

  # Eq 17 is a fixed-point (majorization) step: it maximizes the weighted
  # Gaussian log-density with the mixing weights HELD FIXED at their current
  # values w_k = r_k * phi(Z^(t) | mu_k, Sigma_k).  It is not the stationary
  # point of the self-consistent objective in which the weights also move with
  # z, so the check must hold the weights fixed to be a fair one.
  # p_ij in Eq 17 is phi(Z_i^(t) | mu_j, Sigma_j): the FULL density at the
  # current iterate, whose missing entries are the responsibility-weighted mean
  # (the value fill_data() starts from) -- not the marginal on observed
  # coordinates.  Using the marginal here would define a different objective.
  cur0 <- obs
  cur0[is.na(obs)] <- as.numeric(r %*% mu[, is.na(obs), drop = FALSE])
  dens0 <- vapply(1:K, function(k) exp(o_dmvnorm_obs(cur0, mu[k, ], sigma[, , k])), numeric(1))
  w_fixed <- r * dens0
  w_fixed <- w_fixed / sum(w_fixed)
  qfun <- function(z) {
    full <- obs; full[is.na(obs)] <- z
    sum(w_fixed * vapply(1:K, function(k) o_dmvnorm_obs(full, mu[k, ], sigma[, , k]),
                         numeric(1)))
  }
  opt <- stats::optim(c(0, 0), function(z) -qfun(z), method = "BFGS",
                      control = list(reltol = 1e-14))
  expect_gte(qfun(pkg[is.na(obs)]) + 1e-6, -opt$value)
  # and the closed form should BE the optimizer, not merely as good
  expect_equal(as.numeric(pkg[is.na(obs)]), as.numeric(opt$par), tolerance = 1e-4)
})

test_that("Eqs 19/20: bootstrap CIs match hand-computed intervals", {
  skip_on_cran()
  d <- sim_lucid("early", N = 250, K = 2, P = 2, M = 3, family = "normal", seed = 32)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  set.seed(99)
  b <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                   model = fit, R = 40))
  ci <- LUCIDus:::gen_ci(b$bootstrap, conf = 0.95, min_valid = 5L)
  for (i in seq_len(min(4, length(b$bootstrap$t0)))) {
    hand <- o_boot_ci(b$bootstrap$t0[i], b$bootstrap$t[, i], conf = 0.95)
    expect_equal(unname(ci[i, c("norm_lower", "norm_upper")]),
                 unname(hand$normal), tolerance = 1e-6)
    expect_equal(unname(ci[i, c("perc_lower", "perc_upper")]),
                 unname(hand$percentile), tolerance = 1e-6)
  }
})

# ---------------------------------------------------------------------------
# Eqs 14-16: the PENALIZED estimators.  Until 3.3.0 these were checked only
# through their consequences (selection is monotone in the penalty, a
# degenerate selection is recorded) and never against the optimality
# conditions the equations assert.  Two of the three are solved by external
# optimizers, so the oracle is the condition rather than a recomputation --
# see the o_* definitions in helper-oracle.R.
# ---------------------------------------------------------------------------

test_that("Eq 14: the G -> X lasso solution satisfies the multinomial KKT conditions", {
  set.seed(11)
  n <- 300; P <- 6
  G <- matrix(stats::rnorm(n * P), n, P)
  pr <- 1 / (1 + exp(-(G %*% c(1.2, -0.9, 0, 0, 0.5, 0))))
  r <- cbind(pr, 1 - pr)
  for (lam in c(0.01, 0.03, 0.08)) {
    # through the package's own M-step, not a bare glmnet() call
    b <- Mstep_G(G, r, selectG = TRUE, penalty = lam, dimG = P, dimCoG = 0L, K = 2L)
    a0 <- b[, 1]
    beta <- t(b[, -1, drop = FALSE])                     # P x K, original scale
    k <- o_lasso_kkt(G, r, beta, a0, lam)
    info <- paste("lambda =", lam)
    # without this the next three assertions are vacuous
    expect_gt(k$n_active, 0L)
    # glmnet's own convergence slack is the floor here; measured ~3e-4
    expect_lt(k$stationarity, 1e-3)
    expect_lt(k$slack, 1e-3)
    expect_true(k$sign_ok, info = info)
  }
})

test_that("Eq 14: penalty.factor = 0 keeps CoG covariates out of the penalty", {
  set.seed(12)
  n <- 300; P <- 4; nC <- 2
  G <- matrix(stats::rnorm(n * P), n, P)
  CoG <- matrix(stats::rnorm(n * nC), n, nC)
  pr <- 1 / (1 + exp(-(G %*% c(1, -1, 0, 0) + CoG %*% c(0.8, -0.8))))
  r <- cbind(pr, 1 - pr)
  X <- cbind(G, CoG)
  # a penalty heavy enough to zero every penalized exposure
  b <- Mstep_G(X, r, selectG = TRUE, penalty = 5, dimG = P, dimCoG = nC, K = 2L)
  beta <- t(b[, -1, drop = FALSE])
  expect_true(all(abs(beta[seq_len(P), ]) < 1e-8))        # exposures gone
  expect_false(all(abs(beta[P + seq_len(nC), ]) < 1e-8))  # covariates retained
  # the KKT condition on an unpenalized column is that its gradient vanishes,
  # not that |grad| hits a bound
  k <- o_lasso_kkt(X, r, beta, b[, 1], 5, pf = c(rep(1, P), rep(0, nC)))
  expect_lt(k$unpenalized_grad, 1e-3)
  expect_true(k$sign_ok)
})

test_that("Eq 15: the penalized mean matches an independent derivation of the sweep", {
  set.seed(4)
  n <- 250; Q <- 4
  z <- matrix(stats::rnorm(n * Q), n, Q); z[, 2] <- z[, 2] + 2
  r <- cbind(stats::runif(n)); r <- cbind(r, 1 - r)
  mu_k <- colMeans(z)
  S <- crossprod(t(t(z) - mu_k) * sqrt(r[, 1])) / sum(r[, 1])
  W <- safe_solve(check_and_stabilize_sigma(S))

  n_nz <- integer(0)
  for (rho in c(0, 1, 5, 20, 100, 500)) {
    impl <- est_mu(j = 1, rho = rho, z = z, r = r, mu = mu_k, wi = W)
    expect_equal(impl, o_est_mu(rho, z, r, mu_k, W), tolerance = 1e-10,
                 info = paste("rho =", rho))
    # the zero pattern is exactly the soft-threshold set
    cx <- o_est_mu_threshold(z, r, mu_k, W)
    expect_equal(abs(impl) < 1e-12, abs(cx) <= rho, info = paste("rho =", rho))
    n_nz <- c(n_nz, sum(abs(impl) > 1e-12))
  }
  # heavier shrinkage can never retain MORE coordinates
  expect_true(all(diff(n_nz) <= 0L),
              info = paste("nonzero counts:", paste(n_nz, collapse = ",")))
  expect_equal(n_nz[length(n_nz)], 0L)     # rho = 500 zeroes everything
})

test_that("Eq 16: the glasso covariance satisfies the graphical-lasso KKT conditions", {
  set.seed(4)
  n <- 250; Q <- 4
  z <- matrix(stats::rnorm(n * Q), n, Q)
  r <- cbind(stats::runif(n)); r <- cbind(r, 1 - r)
  mu_k <- colMeans(z)
  S <- crossprod(t(t(z) - mu_k) * sqrt(r[, 1])) / sum(r[, 1])
  any_active <- FALSE
  for (rho in c(0.02, 0.08, 0.2)) {
    gl <- glasso::glasso(S, rho)
    k <- o_glasso_kkt(S, rho, gl$w, gl$wi)
    info <- paste("rho =", rho)
    expect_lt(k$inverse, 1e-6)                  # W is really Theta^{-1}
    expect_lte(k$bound, rho + 1e-8)              # |W - S| <= rho off-diagonal
    expect_lt(k$symmetric, 1e-10)
    expect_gt(k$min_eigen, 0)                    # positive definite
    # A heavy enough penalty zeroes every off-diagonal precision entry, which
    # leaves no active set for the equality/sign conditions to be about -- so
    # they are only meaningful, and only checked, where one survives.
    if (k$n_active > 0L) {
      any_active <- TRUE
      expect_lt(k$equality, 1e-6)                # equality where Theta != 0
      expect_true(k$sign_ok, info = info)
    }
  }
  # ... and the sweep has to exercise that branch at least once, or this test
  # would only ever be checking the bound
  expect_true(any_active)
})

test_that("Eq 16: the covariance the M-step actually uses is the glasso solution", {
  # penalized_cluster_block() is shared by the early and parallel M-steps, so
  # this covers both; it is also where the penalty.cov <= 0 short-circuit lives.
  set.seed(7)
  n <- 200; Q <- 3
  z <- matrix(stats::rnorm(n * Q), n, Q)
  r <- cbind(stats::runif(n)); r <- cbind(r, 1 - r)
  mu_k <- colMeans(z)
  S <- crossprod(t(t(z) - mu_k) * sqrt(r[, 1])) / sum(r[, 1])

  rho_cov <- 0.1
  blk <- penalized_cluster_block(z = z, r = r, k = 1, mu_k = mu_k,
                                 penalty.mu = 0, penalty.cov = rho_cov)
  ref <- glasso::glasso(S, rho_cov)
  expect_equal(blk$sigma, ref$w, tolerance = 1e-8)
  k <- o_glasso_kkt(S, rho_cov, blk$sigma, ref$wi)
  expect_gt(k$n_active, 0L)
  expect_lt(k$equality, 1e-6)
  expect_true(k$sign_ok)

  # penalty.cov <= 0 takes the documented closed form: the empirical
  # covariance about the current mean, with no glasso() call and so no rank
  # warning (which used to fire once per cluster per layer per iteration)
  expect_silent(
    blk0 <- penalized_cluster_block(z = z, r = r, k = 1, mu_k = mu_k,
                                    penalty.mu = 0, penalty.cov = 0))
  expect_equal(blk0$sigma, S, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# The BIC counting contract.  All three of these are documented (see
# tune_lucid()'s "Parameter counting and BIC caveats" section and
# summary_lucid), but nothing asserted them, so a future change could move
# every published BIC silently.  They are deliberate choices, not oversights,
# and these tests are what hold them in place.
# ---------------------------------------------------------------------------

test_that("the covariance df is the unconstrained count, whatever geometry was fitted", {
  # K * M(M+1)/2 regardless of init_omic.data.model.  Charging the geometry's
  # own (smaller) count is opt-in, because correcting it moves every printed
  # BIC and therefore any previously reported tuning result.
  withr::local_options(LUCIDus.geometry_df = FALSE)
  for (mn in c("EEV", "VVV", "EII")) {
    expect_equal(covariance_npars(5L, 2L, model_name = mn),
                 2L * 5L * 6L / 2L, info = mn)
  }

  withr::local_options(LUCIDus.geometry_df = TRUE)
  # with the option on it is mclust's own count for that geometry, which for
  # EII is dramatically smaller than the unstructured 30
  expect_equal(covariance_npars(5L, 2L, model_name = "EII"),
               mclust::nVarParams("EII", d = 5, G = 2))
  expect_lt(covariance_npars(5L, 2L, model_name = "EII"), 30)
  expect_equal(covariance_npars(5L, 2L, model_name = "VVV"),
               mclust::nVarParams("VVV", d = 5, G = 2))

  # a penalized fit estimates an unstructured/glasso covariance, so it keeps
  # the full count even when the option is on
  expect_equal(covariance_npars(5L, 2L, model_name = "EII", penalized = TRUE),
               2L * 5L * 6L / 2L)
  # and an unknown/absent geometry falls back rather than erroring
  expect_equal(covariance_npars(5L, 2L, model_name = NULL), 30)
  expect_equal(covariance_npars(5L, 2L, model_name = "not-a-model"), 30)
})

test_that("Eq 18 credits deselected variables only, never covariance sparsity", {
  # Eq 18 defines the penalized BIC as D - D_G - D_Z: the credit is per
  # DESELECTED VARIABLE.  Rho_Z_Cov zeroes entries of the PRECISION matrix, and
  # those earn no credit -- which is the paper's definition, not an omission.
  # Crediting them would be an extension beyond Eq 18 and would change which
  # candidate tuning selects, so it is pinned here.
  d <- sim_lucid("early", N = 300, K = 2, M = 4, family = "normal", seed = 31)
  npars <- function(rho_cov) {
    f <- suppressWarnings(suppressMessages(
      lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early", family = "normal",
            K = 2, Rho_Z_Cov = rho_cov, seed = 5, max_itr = 25,
            max_tot.itr = 50)))
    summary(f, auto_print = FALSE)$model_fit$n_parameters
  }
  # the sweep straddles the penalty at which glasso goes from a dense to a
  # fully sparse precision matrix (between 0.4 and 0.8 on this data), so the
  # invariance below is a real claim and not a comparison of penalties that
  # happen to do nothing
  counts <- vapply(c(0, 0.4, 0.8, 3), npars, numeric(1))
  expect_true(all(counts == counts[1]),
              info = paste("counts:", paste(counts, collapse = ",")))

  # The premise, established directly rather than inferred from the fit: the
  # graphical lasso really does zero precision entries at these penalties, so
  # there IS sparsity on offer that the parameter count declines to credit.
  # (It cannot be read back off the fitted object, which stores glasso's
  # COVARIANCE -- dense by construction, and re-inverting it does not recover
  # the exact zeros.)
  S <- stats::cov(d$Z)
  # on this data (diagonal ~1.5-1.8) the threshold sits between 0.4 and 0.8;
  # at 0.8 all 12 off-diagonal entries are zero
  expect_equal(sum(glasso::glasso(S, 0.4)$wi[row(S) != col(S)] == 0), 0L)
  zeroed <- vapply(c(0.8, 1.5, 3), function(rho) {
    Theta <- glasso::glasso(S, rho)$wi
    off <- row(Theta) != col(Theta)
    sum(Theta[off] == 0)
  }, numeric(1))
  expect_true(all(zeroed > 0),
              info = paste("zeroed off-diagonals:", paste(zeroed, collapse = ",")))
  # and the count formula has no term that could have credited them
  expect_equal(covariance_npars(ncol(d$Z), 2L, model_name = NULL,
                                penalized = TRUE),
               2L * ncol(d$Z) * (ncol(d$Z) + 1L) / 2L)
})
