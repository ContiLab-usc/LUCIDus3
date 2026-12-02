# Heavy: fits multiple LUCID models; runs locally and in CI, not on CRAN.
skip_on_cran()

# F1: relabelling invariance, and "every reported block refers to the same
# cluster".  The 3.0.3 gamma display bug -- correct estimate, wrong label -- is
# exactly the failure class these tests exist to catch.

test_that("the likelihood is invariant to a cluster relabelling", {
  d <- sim_lucid("early", N = 400, K = 2, M = 4, family = "normal", seed = 51)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  S <- simplify2array(fit$res_Sigma)
  base <- o_estep_early(d$G, d$Z, d$Y, fit$res_Beta, fit$res_Mu, S,
                        fit$res_Gamma$cluster_effect, fit$res_Gamma$sigma, "normal", TRUE)
  perm <- c(2, 1)
  bperm <- fit$res_Beta[perm, , drop = FALSE]
  bperm <- sweep(bperm, 2, bperm[1, ], "-")
  sw <- o_estep_early(d$G, d$Z, d$Y, bperm, fit$res_Mu[perm, , drop = FALSE], S[, , perm],
                      fit$res_Gamma$cluster_effect[perm], fit$res_Gamma$sigma[perm],
                      "normal", TRUE)
  expect_equal(base$loglik, sw$loglik, tolerance = 1e-8)
  expect_equal(unname(base$r), unname(sw$r[, perm]), tolerance = 1e-10)
})

test_that("clusters are ordered by outcome level and beta is rebased on cluster 1", {
  for (fam in c("normal", "binary")) {
    d <- sim_lucid("early", N = 400, K = 3, M = 4, family = fam, seed = 52)
    fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                  family = fam, K = 3, init_omic.data.model = "VVV"))
    expect_false(is.unsorted(fit$res_Gamma$cluster_effect), info = fam)
    expect_true(all(fit$res_Beta[1, ] == 0), info = fam)
  }
})

test_that("gamma contrasts reconstruct the absolute cluster levels", {
  # This is the 3.0.3 regression: beta held absolute means but printed as if
  # reference-coded, so the reported cluster-2 "effect" was its own mean.
  for (K in c(2, 3)) {
    d <- sim_lucid("early", N = 400, K = K, M = 4, family = "normal", seed = 53)
    fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                  family = "normal", K = K, init_omic.data.model = "VVV"))
    b <- as.numeric(fit$res_Gamma$beta)
    rebuilt <- c(b[1], b[1] + b[seq.int(2, K)])
    expect_equal(rebuilt, as.numeric(fit$res_Gamma$cluster_effect), tolerance = 1e-8)
    # the first coefficient is cluster 1's LEVEL, not zero
    expect_false(isTRUE(all.equal(b[1], 0)))
  }
})

test_that("inclusion.p column k corresponds to mu row k", {
  d <- sim_lucid("early", N = 500, K = 3, M = 4, family = "normal", seed = 54)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 3, init_omic.data.model = "VVV"))
  r <- fit$inclusion.p
  expect_equal(unname((t(r) %*% d$Z) / colSums(r)), unname(fit$res_Mu), tolerance = 1e-2)
})

test_that("summary tables move together with the cluster labels", {
  d <- sim_lucid("early", N = 400, K = 2, M = 4, family = "normal", seed = 55)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                family = "normal", K = 2, init_omic.data.model = "VVV"))
  s <- summary(fit, auto_print = FALSE)
  # mu table column k is res_Mu row k
  expect_equal(unname(as.matrix(s$parameters$mu)), unname(fit$res_Mu), tolerance = 1e-12)
  # gamma table is the reference-coded vector
  expect_equal(as.numeric(s$parameters$gamma$beta), as.numeric(fit$res_Gamma$beta))
})

test_that("parallel relabelling permutes Beta, Mu, Sigma and the posterior together", {
  d <- sim_lucid("parallel", N = 300, K = c(2, 2), n_layer = 2, M = 3,
                 family = "normal", seed = 56)
  fit <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, K = list(2, 2),
                                lucid_model = "parallel", family = "normal"))
  for (i in 1:2) {
    r <- fit$inclusion.p[[i]]
    expect_posterior_valid(r)
    # weighted means of the layer's own Z recover that layer's Mu
    expect_equal(unname((t(r) %*% fit$Z[[i]]) / colSums(r)),
                 unname(fit$res_Mu[[i]]), tolerance = 5e-2, info = paste("layer", i))
    expect_equal(nrow(fit$res_Beta$Beta[[i]]), fit$K[i] - 1L)
  }
})

test_that("multi-start reports the best optimum, not an arbitrary one (D10)", {
  skip_on_cran()
  d <- sim_lucid("early", N = 400, K = 2, M = 4, family = "normal", seed = 57)
  # Multi-start's first start reuses the supplied seed, so it can never do worse
  # than the corresponding single-start fit.  (It is not comparable to an
  # arbitrary OTHER seed, which may happen to find a better optimum.)
  single <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                   family = "normal", K = 2,
                                   init_omic.data.model = "VVV", seed = 123))
  multi <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                                  family = "normal", K = 2, init_omic.data.model = "VVV",
                                  seed = 123, n_starts = 5))
  expect_gte(multi$likelihood, single$likelihood - 1e-6)
  expect_equal(multi$likelihood, max(multi$em_control$start_loglik, na.rm = TRUE))
  expect_equal(multi$em_control$n_starts, 5L)
  expect_true(multi$em_control$n_starts_ok >= 1L)

  # and it must actually be selecting: with a spread across starts, the chosen
  # fit is strictly better than the worst one
  sl <- multi$em_control$start_loglik
  skip_if(diff(range(sl, na.rm = TRUE)) < 1e-6, "starts all reached the same optimum")
  expect_gt(multi$likelihood, min(sl, na.rm = TRUE))
})

test_that("convergence status is reported honestly (D10)", {
  d <- sim_lucid("early", N = 300, K = 2, M = 4, family = "normal", seed = 58)
  ok <- suppressMessages(lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                               family = "normal", K = 2, init_omic.data.model = "VVV"))
  expect_true(ok$em_control$converged)
  expect_gt(ok$em_control$n_iter, 0)

  expect_warning(
    bad <- lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early",
                 family = "normal", K = 2, init_omic.data.model = "VVV",
                 max_itr = 2, max_tot.itr = 4),
    "max_itr"
  )
  expect_false(bad$em_control$converged)
})


# ---------------------------------------------------------------------------
# Cluster labelling across EVERY model type and BOTH outcome families.
#
# The tests above establish the contract on the early model with a continuous
# outcome. These extend it to the combinations that were previously unpinned:
# parallel and serial, and the binary outcome, including under missing data and
# through the bootstrap. The contract has four parts, and all four have to hold
# together -- an inconsistently permuted block is exactly the "correct
# estimate, wrong label" failure this file exists to catch.
# ---------------------------------------------------------------------------

lab_inputs <- function(n = 400) {
  list(G = sim_data$G[seq_len(n), , drop = FALSE],
       Zall = sim_data$Z[seq_len(n), , drop = FALSE],
       normal = sim_data$Y_normal[seq_len(n), , drop = FALSE],
       binary = sim_data$Y_binary[seq_len(n), , drop = FALSE],
       n = n)
}

# Inject missingness into an omics block, in the pattern asked for.
lab_miss <- function(Z, kind, n) {
  if (kind == "none") return(Z)
  set.seed(7)
  if (kind == "sporadic") {
    idx <- arrayInd(sample(length(Z), floor(0.1 * length(Z))), dim(Z))
    Z[idx] <- NA
  } else {
    Z[sample(n, floor(0.15 * n)), ] <- NA
  }
  Z
}

lab_fit <- function(lm, fam, kind = "none", d = lab_inputs()) {
  Z <- if (lm == "early") lab_miss(d$Zall[, 1:5, drop = FALSE], kind, d$n) else
    list(lab_miss(d$Zall[, 1:5, drop = FALSE], kind, d$n),
         lab_miss(d$Zall[, 6:10, drop = FALSE], kind, d$n))
  K <- if (lm == "early") 3 else list(2, 2)
  set.seed(1)
  fit <- suppressWarnings(suppressMessages(
    lucid(G = d$G, Y = d[[fam]], Z = Z, lucid_model = lm, family = fam, K = K,
          max_itr = 25, max_tot.itr = 50, seed = 1008)
  ))
  list(fit = fit, Z = Z, Y = d[[fam]], G = d$G)
}

# The cluster-to-outcome model's clusters are ordered by increasing outcome
# level, whichever model type and outcome family produced them.
test_that("clusters are ordered by increasing outcome risk for every model and family", {
  for (lm in c("early", "parallel", "serial")) {
    for (fam in c("normal", "binary")) {
      for (kind in c("none", "sporadic", "listwise")) {
        f <- lab_fit(lm, fam, kind)$fit
        info <- paste(lm, fam, kind)
        if (inherits(f, "lucid_parallel")) {
          # one additive effect per layer; each layer ordered within itself
          for (e in f$res_Gamma$Gamma$effects) {
            expect_equal(e[1], 0, info = info)
            expect_true(all(diff(e) >= -1e-8), info = info)
          }
        } else {
          # a serial chain is relabelled by outcome at its FINAL stage, the
          # only one with an outcome to order by
          last <- if (inherits(f, "lucid_serial")) f$submodel[[length(f$submodel)]] else f
          lv <- LUCIDus:::early_gamma_levels(last$res_Gamma, last$K)
          expect_true(all(diff(lv) >= -1e-8), info = info)
        }
      }
    }
  }
})

test_that("relabelling rebases the intercept and effects without changing the model", {
  # The decisive part: `predict_lucid()` recomputes the posterior from the
  # stored parameters, so if beta, mu, sigma, gamma and the responsibilities
  # had not been permuted *together*, the recomputed posterior would not match
  # the one the fit stored.
  for (lm in c("early", "parallel", "serial")) {
    for (fam in c("normal", "binary")) {
      o <- lab_fit(lm, fam)
      f <- o$fit
      info <- paste(lm, fam)

      if (inherits(f, "lucid_parallel")) {
        for (e in f$res_Gamma$Gamma$effects) expect_equal(e[1], 0, info = info)
      } else {
        last <- if (inherits(f, "lucid_serial")) f$submodel[[length(f$submodel)]] else f
        # the reference cluster's assignment coefficients are exactly zero
        expect_equal(unname(last$res_Beta[1, ]), rep(0, ncol(last$res_Beta)),
                     info = info)
        # and the outcome intercept IS the reference cluster's absolute level,
        # so the contrasts reconstruct the levels
        lv <- LUCIDus:::early_gamma_levels(last$res_Gamma, last$K)
        expect_equal(as.numeric(last$res_Gamma$beta[1]), lv[1], info = info)
      }

      pr <- suppressWarnings(suppressMessages(
        predict_lucid(model = f, G = o$G, Z = o$Z, Y = o$Y, verbose = FALSE)
      ))
      cmp <- function(a, b) {
        expect_equal(unname(as.matrix(a)), unname(as.matrix(b)),
                     tolerance = 1e-6, info = info)
      }
      if (is.list(f$inclusion.p)) {
        for (i in seq_along(f$inclusion.p)) cmp(f$inclusion.p[[i]], pr$inclusion.p[[i]])
      } else {
        cmp(f$inclusion.p, pr$inclusion.p)
      }
    }
  }
})

test_that("bootstrap replicates carry the reference fit's cluster labels", {
  # Each replicate is an independent refit and so is relabelled by its own
  # outcome ordering; boot_lucid() then permutes it onto the reference fit's
  # labels. If that failed, a well-identified cluster effect would be
  # sign-split about 50/50 across replicates rather than concentrated on the
  # reference's side -- which is the label-switching contamination the
  # alignment exists to remove.
  #
  # Tested on the *best-identified* cluster effect. The property is only
  # diagnostic where the effect is well separated from zero: a near-null
  # contrast crosses zero from ordinary sampling noise, which is
  # indistinguishable from switching by this measure and says nothing about
  # labelling. (Under the outcome ordering the largest |effect| is the
  # top-versus-reference contrast.)
  d <- lab_inputs()
  for (fam in c("normal", "binary")) {
    Z <- d$Zall[, 1:5, drop = FALSE]
    set.seed(1)
    fit <- suppressWarnings(suppressMessages(
      lucid(G = d$G, Z = Z, Y = d[[fam]], lucid_model = "early", family = fam,
            K = 2, max_itr = 25, max_tot.itr = 50, seed = 1008)
    ))
    b <- suppressWarnings(suppressMessages(
      boot_lucid(G = d$G, Z = Z, Y = d[[fam]], model = fit, R = 30)
    ))
    cl <- grep("^LC[0-9]+$", names(b$bootstrap$t0))
    expect_gt(length(cl), 0L)
    i <- cl[which.max(abs(b$bootstrap$t0[cl]))]
    # the planted signal is strong, so this contrast is far from zero -- which
    # is what makes the sign check below meaningful
    expect_gt(abs(b$bootstrap$t0[i]), 0.5)
    v <- b$bootstrap$t[, i]
    v <- v[is.finite(v)]
    expect_gt(length(v), 10L)
    expect_gt(mean(sign(v) == sign(b$bootstrap$t0[i])), 0.8)
  }
})

# Eq 6 pairs responsibility column k with mu row k.  Relabelling has to permute
# both together; permuting one alone is the "correct estimate, wrong label"
# failure.  predict_lucid() cannot be the oracle here, because under sporadic
# missingness it marginalises over the missing coordinates while the fit
# integrates an imputation -- they disagree by design.  So the oracle is the
# M-step identity itself, scored against a deliberately swapped permutation:
# these fits are iteration-capped, so the aligned residual is not tiny in
# absolute terms, but a genuine mismatch lands on the between-cluster
# separation and is an order of magnitude worse.
lab_mstep_gap <- function(Zfit, r, mu, perm = NULL) {
  if (!is.null(perm)) mu <- mu[perm, , drop = FALSE]
  keep <- rowSums(!is.na(Zfit)) > 0          # listwise-missing rows carry no mu
  Zf <- Zfit[keep, , drop = FALSE]
  rr <- r[keep, , drop = FALSE]
  max(vapply(seq_len(ncol(rr)), function(k) {
    w <- rr[, k]
    max(abs(colSums(w * Zf) / sum(w) - mu[k, ]))
  }, numeric(1)))
}


test_that("responsibilities and cluster means are permuted together, including under missingness", {
  for (lm in c("early", "parallel", "serial")) {
    for (fam in c("normal", "binary")) {
      for (kind in c("none", "sporadic", "listwise")) {
        info <- paste(lm, fam, kind)
        for (b in lab_mu_blocks(lab_fit(lm, fam, kind)$fit)) {
          K <- ncol(b$r)
          aligned <- lab_mstep_gap(b$Z, b$r, b$mu)
          perms <- utils::combn(K, 2, function(ij) {
            p <- seq_len(K); p[ij] <- rev(p[ij]); p
          }, simplify = FALSE)
          swapped <- min(vapply(perms, function(p)
            lab_mstep_gap(b$Z, b$r, b$mu, p), numeric(1)))
          expect_lt(aligned, swapped / 10)
          # the swap has to be a real contrast, or the comparison is vacuous
          expect_gt(swapped, 0.05 * max(stats::dist(b$mu)))
        }
      }
    }
  }
})
