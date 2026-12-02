# Heavy: fits LUCID models; runs locally and in CI, not on CRAN.
#
# Initialisation robustness. Two failures motivate this file, both found by
# generating data with known clusters and checking what mclust handed LUCID
# before EM took its first step:
#
#   (1) mclust seeds EM from hierarchical agglomeration under VVV, guarded only
#       by `if (n > d)`. Well inside n > d -- measured at n = 800, d = 75 -- that
#       agglomeration collapses onto one component, leaving a single cluster with
#       ~90% of the rows. Minimum cluster proportion was 0.101 at d = 75 and
#       0.129 at d = 150; EM then merely polished a degenerate partition.
#   (2) The fixed "EEV" default is unidentifiable at high dimension: it estimates
#       an orientation per cluster, nVarParams("EEV", 50, 2) = 2500 parameters,
#       and ARI at N = 800 / d = 50 was 0.415. No choice of starting point
#       repairs that -- the geometry itself is the constraint.
#
# Tolerances are calibrated, not guessed. Measured on the generator below
# (6 informative features at SEP, the rest noise, N = 600), ARI was:
#
#            early           parallel / serial
#   d=50     auto 0.980      auto 0.980        <- "auto" is flat across all of these
#            EEV  0.239      EEV  0.987
#   d=100    auto 0.987      auto 0.980
#            EEV  0.024      EEV  0.527
#
# So MIN_ARI = 0.90 sits ~0.08 clear of every measured "auto" value while still
# failing loudly if the collapse returns. Note EEV is NOT uniformly bad: at
# d = 50 the parallel and serial models split 50 features into two 25-feature
# layers, where EEV is still estimable and scores 0.987. EEV only fails where it
# is actually unidentifiable -- the whole block at once (early), or 50 features
# per layer (d = 100). The tests below assert that distinction rather than a
# blanket "auto wins".
#
# Minimum cluster proportion is the diagnostic that detects the collapse
# directly: ARI alone is confounded with separation, and a collapsed fit can
# score a middling ARI for the wrong reason. Measured 0.497-0.500 when healthy
# against 0.157-0.337 when collapsed, so 0.40 separates them cleanly.

skip_on_cran()

N_INIT    <- 600L
SEP       <- 2.4
MIN_ARI   <- 0.90
MIN_PROP  <- 0.40   # measured 0.497-0.500 healthy, 0.157-0.337 collapsed
D_HIGH    <- 50L

# Clusters live in the first `n_sig` features; the rest are pure noise, which is
# what makes a high-dimensional omics block hard. `cov_struct` lets a test ask
# for a truth whose optimal geometry is known a priori.
gen_init <- function(N = N_INIT, n_sig = 6L, n_null = D_HIGH - 6L, K = 2L,
                     cov_struct = c("spherical", "ar1", "cluster_varying"),
                     sep = SEP, seed = 1L) {
  cov_struct <- match.arg(cov_struct)
  set.seed(seed)
  cl <- sample.int(K, N, replace = TRUE)
  mu <- matrix(0, K, n_sig)
  for (k in seq_len(K)) {
    mu[k, ] <- sep * ((k - 1) - (K - 1) / 2) * rep(c(1, -1), length.out = n_sig)
  }
  S <- if (identical(cov_struct, "ar1")) {
    0.6^abs(outer(seq_len(n_sig), seq_len(n_sig), "-"))
  } else {
    diag(n_sig)
  }
  Zs <- mu[cl, , drop = FALSE] + matrix(rnorm(N * n_sig), N, n_sig) %*% chol(S)
  if (identical(cov_struct, "cluster_varying")) {
    Zs <- Zs * ifelse(cl == 1L, 1, 2.5)   # volume differs by cluster
  }
  Z <- cbind(Zs, matrix(rnorm(N * n_null), N, n_null))
  colnames(Z) <- paste0("z", seq_len(ncol(Z)))
  G <- matrix(rbinom(N * 2L, 1L, 0.3), N, 2L)
  colnames(G) <- c("g1", "g2")
  Y <- as.matrix(ifelse(cl == 1L, 0, 1) + rnorm(N, 0, 1))
  list(G = G, Z = Z, Y = Y, cl = cl, K = K)
}

fit_init <- function(model, d, geom, K = NULL, ...) {
  Zarg <- if (identical(model, "early")) d$Z else {
    half <- ncol(d$Z) %/% 2L
    list(d$Z[, seq_len(half), drop = FALSE],
         d$Z[, seq.int(half + 1L, ncol(d$Z)), drop = FALSE])
  }
  Karg <- if (!is.null(K)) K else if (identical(model, "early")) d$K else c(d$K, d$K)
  suppressWarnings(suppressMessages(invisible(capture.output(
    fit <- estimate_lucid(lucid_model = model, G = d$G, Z = Zarg, Y = d$Y,
                          K = Karg, family = "normal",
                          init_omic.data.model = geom, seed = 1L,
                          verbose = FALSE, ...)
  ))))
  fit
}

# Hard assignments from whichever posterior field this strategy carries.
assign_of <- function(fit) {
  p <- fit$inclusion.p
  if (is.list(p)) p <- p[[1]]
  max.col(as.matrix(p))
}
ari_of  <- function(fit, cl) mclust::adjustedRandIndex(assign_of(fit), cl)
prop_of <- function(fit) min(table(assign_of(fit))) / length(assign_of(fit))


test_that("automatic selection recovers clusters across strategies and dimensions", {
  # The flat row of the table in the header: "auto" holds 0.98+ everywhere,
  # which is the property a default needs.
  for (nn in c(D_HIGH - 6L, 94L)) {
    d <- gen_init(n_null = nn, seed = 11L)
    for (model in c("early", "parallel", "serial")) {
      fit <- fit_init(model, d, "auto")
      expect_gt(ari_of(fit, d$cl), MIN_ARI,
                label = paste("auto ARI, d =", nn + 6L, model))
    }
  }
})

test_that("automatic selection rescues the cases where the fixed EEV default fails", {
  # Only where EEV is genuinely unidentifiable. Measured gaps are 0.74 (early,
  # d=50), 0.96 (early, d=100) and 0.45 (parallel/serial, d=100), so a required
  # gap of 0.20 is far inside every one of them.
  cases <- list(list(nn = D_HIGH - 6L, models = "early"),
                list(nn = 94L, models = c("early", "parallel", "serial")))
  for (cs in cases) {
    d <- gen_init(n_null = cs$nn, seed = 11L)
    for (model in cs$models) {
      a <- ari_of(fit_init(model, d, "auto"), d$cl)
      e <- ari_of(fit_init(model, d, "EEV"), d$cl)
      expect_gt(a - e, 0.20,
                label = paste("auto - EEV ARI, d =", cs$nn + 6L, model))
    }
  }
})

test_that("automatic selection is no worse where the fixed default still works", {
  # EEV is estimable at 25 features per layer, and scores 0.987 there against
  # auto's 0.980. Automatic selection must not pay a real price for robustness,
  # but BIC picking a more parsimonious model on a finite sample is allowed to
  # cost a little; 0.05 bounds it.
  d <- gen_init(n_null = D_HIGH - 6L, seed = 11L)
  for (model in c("parallel", "serial")) {
    a <- ari_of(fit_init(model, d, "auto"), d$cl)
    e <- ari_of(fit_init(model, d, "EEV"), d$cl)
    expect_gt(a, e - 0.05, label = paste("auto not materially worse,", model))
  }
})

test_that("the hierarchical start does not collapse onto one component", {
  # The failure this file exists for: a cluster holding ~90% of the rows before
  # EM begins. Checked on the two dimensions where it was measured.
  for (nn in c(D_HIGH - 6L, 94L)) {
    d <- gen_init(n_null = nn, seed = 12L)
    for (model in c("early", "parallel")) {
      fit <- fit_init(model, d, "auto")
      expect_gt(prop_of(fit), MIN_PROP,
                label = paste("min cluster proportion, d =", nn + 6L, model))
    }
  }
})

test_that("auto picks what an exhaustive search would pick", {
  # The load-bearing claim: "auto" is NULL's search minus only the geometries
  # this n and d cannot identify, so it must agree with NULL on the pick. The
  # cluster_varying and ar1 truths matter -- a hand-picked subset of geometries
  # was tried first and lost the pick on AR(1) data, which is why the candidate
  # set is mclust's full list filtered rather than a fixed ladder.
  for (cs in c("spherical", "ar1", "cluster_varying")) {
    d <- gen_init(n_null = 14L, cov_struct = cs, seed = 13L)
    auto <- fit_init("early", d, "auto")
    full <- fit_init("early", d, NULL)
    expect_equal(auto$init_omic.data.model, full$init_omic.data.model,
                 label = paste("auto vs exhaustive pick,", cs))
  }
})

test_that("the selected geometry is identifiable given N", {
  d <- gen_init(seed = 14L)
  fit <- fit_init("early", d, "auto")
  np <- mclust::nVarParams(fit$init_omic.data.model, d = ncol(d$Z), G = d$K)
  expect_lte(np, nrow(d$Z) / 2)
  # and the old default would NOT have passed that bar, which is the point
  expect_gt(mclust::nVarParams("EEV", d = ncol(d$Z), G = d$K), nrow(d$Z) / 2)
})

test_that("the candidate set is pruned at high dimension but never empty", {
  # feasible_geometries() is pure, so assert the SET rather than wall-clock
  # time: a timing assertion would be flaky, and the set is what determines the
  # cost. Dropping the full-covariance geometries is what takes the search from
  # ~56 s to ~0.03 s at d = 50.
  low  <- LUCIDus:::feasible_geometries(d = 8L, K = 2L, n = 800L)
  high <- LUCIDus:::feasible_geometries(d = 50L, K = 2L, n = 800L)
  expect_setequal(low, mclust::mclust.options("emModelNames"))  # nothing pruned
  expect_false("EEV" %in% high)
  expect_false("VVV" %in% high)
  expect_true(all(c("EII", "VVI") %in% high))
  # Degenerate: far more features than rows. The set must stay non-empty, and
  # must contain only the geometries that are still estimable there -- EII and
  # VII have 1 and 2 covariance parameters at any d, so they survive n = 10
  # legitimately rather than by a fallback.
  tiny <- LUCIDus:::feasible_geometries(d = 500L, K = 2L, n = 10L)
  expect_gt(length(tiny), 0L)
  expect_true(all(tiny %in% c("EII", "VII")))
  expect_true("EII" %in% tiny)
})

test_that("a vector of geometries fits and reports the one BIC chose", {
  # Previously the early path stored the whole argument vector in model.best,
  # which reached mclust::mstep() and failed with
  # "EXPR must be a length 1 vector".
  d <- gen_init(n_null = 6L, seed = 15L)
  fit <- fit_init("early", d, c("EEI", "VVI"))
  expect_length(fit$init_omic.data.model, 1L)
  expect_true(fit$init_omic.data.model %in% c("EEI", "VVI"))
})

test_that("every strategy reports a concrete geometry, never the auto sentinel", {
  # boot_lucid() reads fit$init_omic.data.model back to refit, so "auto" leaking
  # onto the fit would make each replicate re-select and bootstrap a different
  # model than the point estimates.
  d <- gen_init(n_null = 6L, seed = 16L)
  known <- mclust::mclust.options("emModelNames")
  for (model in c("early", "parallel", "serial")) {
    fit <- fit_init(model, d, "auto")
    mn <- fit$init_omic.data.model
    expect_true(all(nzchar(mn)), label = paste("non-empty geometry,", model))
    expect_false("auto" %in% mn, label = paste("no sentinel on the fit,", model))
    expect_true(all(mn %in% known), label = paste("valid mclust names,", model))
  }
  expect_length(fit_init("early", d, "auto")$init_omic.data.model, 1L)
  expect_length(fit_init("parallel", d, "auto")$init_omic.data.model, 2L)
})

test_that("an explicit geometry still means exactly that geometry", {
  # Back-compatibility guard: only the unspecified default changed.
  d <- gen_init(n_null = 6L, seed = 17L)
  for (model in c("early", "parallel", "serial")) {
    fit <- fit_init(model, d, "EEV")
    expect_true(all(fit$init_omic.data.model == "EEV"),
                label = paste("EEV honoured,", model))
  }
  per_layer <- fit_init("parallel", d, c("EEI", "VVI"))
  expect_equal(per_layer$init_omic.data.model, c("EEI", "VVI"))
})

test_that("auto selects per layer, not once for all layers", {
  # Layers are different omics types with different dimensions and different
  # covariance structure, so each must run its own filter and its own BIC.
  # Layer 1 is spherical with equal volume; layer 2 has cluster-varying volume.
  set.seed(3)
  N <- N_INIT
  cl <- sample(1:2, N, replace = TRUE)
  core <- function(scale) {
    (outer(ifelse(cl == 1L, 1, -1), 1.3 * c(1, -1, 1, -1)) +
       matrix(rnorm(N * 4L), N, 4L)) * scale
  }
  Z <- list(cbind(core(1), matrix(rnorm(N * 2L), N, 2L)),
            cbind(core(ifelse(cl == 1L, 1, 2.5)), matrix(rnorm(N * 2L), N, 2L)))
  for (i in 1:2) colnames(Z[[i]]) <- paste0("l", i, "_z", 1:6)
  G <- matrix(rbinom(N * 2L, 1L, 0.3), N, 2L); colnames(G) <- c("g1", "g2")
  Y <- as.matrix(ifelse(cl == 1L, 0, 1) + rnorm(N, 0, 1))
  suppressWarnings(suppressMessages(invisible(capture.output(
    fit <- estimate_lucid(lucid_model = "parallel", G = G, Z = Z, Y = Y,
                          K = c(2, 2), family = "normal", seed = 1L,
                          verbose = FALSE)
  ))))
  expect_length(fit$init_omic.data.model, 2L)
  # the equal-volume layer must not be given a cluster-varying geometry, and
  # the cluster-varying layer must be: "V" in the first position means varying
  # volume across clusters
  expect_false(substr(fit$init_omic.data.model[1], 1, 1) == "V")
  expect_true(substr(fit$init_omic.data.model[2], 1, 1) == "V")
})

test_that("an auto fit can be bootstrapped", {
  # boot_lucid() reads model$init_omic.data.model and refits under it. The
  # sentinel leaking onto the fit would make every replicate re-select a
  # geometry, bootstrapping a different model than the point estimates; a
  # concrete name is what prevents that. R is tiny on purpose -- this is a
  # contract check, not a coverage study.
  d <- gen_init(N = 300L, n_sig = 4L, n_null = 2L, seed = 19L)
  suppressWarnings(suppressMessages(invisible(capture.output(
    fit <- estimate_lucid(lucid_model = "early", G = d$G, Z = d$Z, Y = d$Y,
                          K = 2L, family = "normal", seed = 1L, verbose = FALSE)
  ))))
  expect_length(fit$init_omic.data.model, 1L)
  expect_false(identical(fit$init_omic.data.model, "auto"))
  suppressWarnings(suppressMessages(invisible(capture.output(
    bt <- boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = fit, R = 4L)
  ))))
  expect_gt(bt$boot_status$n_valid, 0L)
})

test_that("an unusable geometry argument is rejected with a usable message", {
  d <- gen_init(n_null = 2L, N = 120L, seed = 18L)
  expect_error(fit_init("early", d, "NOPE"), "unknown .init_omic.data.model")
  expect_error(fit_init("early", d, "NOPE"), "EII")          # names the valid set
  # "auto" is a whole-model instruction and must not be recycled per layer
  expect_error(fit_init("parallel", d, c("auto", "EEV")), "cannot be combined")
})
