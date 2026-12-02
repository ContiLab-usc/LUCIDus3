# Regression tests for the 2026 "review every user-facing function" audit
# pass. Cheap, direct unit tests for the internal helpers come first (no
# model fitting); heavier end-to-end checks that need a real EM fit are
# marked skip_on_cran() and grouped at the bottom.
#
# Fixes covered:
#  - boot_lucid(): align_replicate_serial() now re-references a downstream
#    stage's transition coefficients when the UPSTREAM stage is a
#    lucid_parallel submodel too (previously only an early_lucid upstream
#    stage was handled; a parallel upstream silently skipped re-referencing).
#  - estimate_lucid(): the parallel-model EM loop no longer crashes with
#    "object 'res_Beta' not found" at max_itr = 0 (off-by-one vs. the
#    early-model loop, which already tolerates max_itr = 0).
#  - get_selected_G()/get_selected_Z(): `layer` accepts a layer NAME (as
#    documented), not only an integer index.
#  - tune_lucid()/tune_lucid_auxi(): a `verbose` argument forwarded through
#    `...` (e.g. via lucid(..., verbose = TRUE)) no longer crashes with
#    "formal argument 'verbose' matched by multiple actual arguments".
#  - lucid(): the post-tuning unpenalized refit is skipped when it would
#    exactly reproduce the already-fitted best_model (every feature kept,
#    winning candidate already at Rho = 0), without changing the result.
#  - summary_lucid_auxi(): the parallel branch no longer discards a supplied
#    boot.se (previously hard-coded to NULL).

# ------------------------------------------------------------------ cheap: ----
# .reref_downstream_beta() -- direct algebra check, no model fitting

test_that(".reref_downstream_beta re-references a single upstream block correctly", {
  # 2 non-reference downstream rows x (intercept + 2 transition cols, K_prev=3)
  B <- matrix(c(
    1.0, 0.5, -0.3,   # row 1: b0, e2, e3 (e1 = 0 implicitly)
    2.0, 1.5,  0.7
  ), nrow = 2, byrow = TRUE)

  perm <- c(2L, 3L, 1L)  # new reference (perm[1]) is old cluster 2
  out <- LUCIDus:::.reref_downstream_beta(B, list(perm))

  # Hand-computed expectation for row 1: e = c(0, 0.5, -0.3) (old clusters 1,2,3)
  # new_b0 = b0 + e[perm[1]] = 1.0 + e[2] = 1.0 + 0.5 = 1.5
  # new_e  = e[perm][-1] - e[perm[1]] = e[c(2,3,1)][-1] - e[2]
  #        = c(e[3], e[1]) - e[2] = c(-0.3, 0) - 0.5 = c(-0.8, -0.5)
  expect_equal(out[1, ], c(1.5, -0.8, -0.5), tolerance = 1e-10)

  # Row 2: e = c(0, 1.5, 0.7)
  # new_b0 = 2.0 + 1.5 = 3.5; new_e = c(0.7, 0) - 1.5 = c(-0.8, -1.5)
  expect_equal(out[2, ], c(3.5, -0.8, -1.5), tolerance = 1e-10)
})

test_that(".reref_downstream_beta is a no-op for the identity permutation", {
  B <- matrix(c(1, 0.5, -0.3, 2, 1.5, 0.7), nrow = 2, byrow = TRUE)
  out <- LUCIDus:::.reref_downstream_beta(B, list(1:3))
  expect_equal(out, B)
})

test_that(".reref_downstream_beta sums intercept shifts across multiple upstream blocks", {
  # 1 row, intercept + block1 (K=3, 2 cols) + block2 (K=2, 1 col)
  B <- matrix(c(1.0,  0.5, -0.3,   0.4), nrow = 1)
  perm1 <- c(2L, 3L, 1L)
  perm2 <- c(2L, 1L)
  out <- LUCIDus:::.reref_downstream_beta(B, list(perm1, perm2))

  # Block 1 contribution (as above): new_b0_1 = 1.5, new_e1 = c(-0.8, -0.5)
  # Block 2: e = c(0, 0.4); new_b0_2 = e[perm2[1]] = e[2] = 0.4;
  #          new_e2 = e[perm2][-1] - e[perm2[1]] = e[1] - e[2] = -0.4
  # total intercept = 1.0 + 0.5 (block1 shift) + 0.4 (block2 shift) = 1.9
  expect_equal(out[1, 1], 1.9, tolerance = 1e-10)
  expect_equal(out[1, 2:3], c(-0.8, -0.5), tolerance = 1e-10)
  expect_equal(out[1, 4], -0.4, tolerance = 1e-10)
})

test_that(".reref_downstream_beta leaves B unchanged if the block layout doesn't fit", {
  B <- matrix(1:4, nrow = 1)  # only 4 columns
  # a K=5 block needs 4 transition columns plus an intercept -> doesn't fit
  out <- LUCIDus:::.reref_downstream_beta(B, list(c(2, 3, 4, 5, 1)))
  expect_equal(out, B)
})

# align_replicate_parallel()'s "layer_perms" attribute is exercised for real
# (via a full model fit + bootstrap) by the "align_replicate_serial
# re-references a downstream stage..." test further below, which is a more
# faithful check than a hand-built fixture for this internal path.

# ------------------------------------------------------------------ cheap: ----
# .resolve_layer_index() -- layer-by-name resolution

test_that(".resolve_layer_index resolves a name, an index, and rejects a bad name", {
  Z <- list(methylation = matrix(0, 2, 2), proteomics = matrix(0, 2, 2))
  expect_equal(LUCIDus:::.resolve_layer_index("methylation", Z, 2), 1L)
  expect_equal(LUCIDus:::.resolve_layer_index("proteomics", Z, 2), 2L)
  expect_equal(LUCIDus:::.resolve_layer_index(2, Z, 2), 2L)
  expect_null(LUCIDus:::.resolve_layer_index(NULL, Z, 2))
  expect_error(LUCIDus:::.resolve_layer_index("nope", Z, 2), "not found")
  expect_error(LUCIDus:::.resolve_layer_index(5, Z, 2), "out of range")
})

test_that(".resolve_layer_index falls back to default 'Layer i' labels when Z is unnamed", {
  Z <- list(matrix(0, 2, 2), matrix(0, 2, 2))
  expect_equal(LUCIDus:::.resolve_layer_index("Layer 1", Z, 2), 1L)
  expect_equal(LUCIDus:::.resolve_layer_index("Layer 2", Z, 2), 2L)
})

# ------------------------------------------------------------------ cheap: ----
# .drop_colliding_dot() -- verbose/... collision guard

test_that(".drop_colliding_dot removes a colliding name and warns", {
  dots <- list(verbose = TRUE, seed = 5)
  expect_warning(LUCIDus:::.drop_colliding_dot(dots, "verbose"), "verbose_tune")
  out <- suppressWarnings(LUCIDus:::.drop_colliding_dot(dots, "verbose"))
  expect_null(out$verbose)
  expect_equal(out$seed, 5)
})

test_that(".drop_colliding_dot is a silent no-op when there's nothing to drop", {
  dots <- list(seed = 5)
  expect_silent(out <- LUCIDus:::.drop_colliding_dot(dots, "verbose"))
  expect_equal(out, dots)
})

# ---------------------------------------------------------------- heavier: ----
# Everything below fits real models; skip on CRAN.
skip_on_cran()

test_that("tune_lucid()/lucid() no longer crash when 'verbose' is forwarded through ...", {
  set.seed(5)
  n <- 80
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- matrix(rnorm(n * 4), n, 4)
  Y <- matrix(rnorm(n), ncol = 1)

  # Previously: "formal argument 'verbose' matched by multiple actual arguments"
  expect_error(
    invisible(capture.output(
      out <- tune_lucid(G = G, Z = Z, Y = Y, lucid_model = "early", K = 2,
                        verbose_tune = FALSE, verbose = FALSE,
                        max_itr = 5, max_tot.itr = 15)
    )),
    NA
  )
  expect_true(is.list(out) && !is.null(out$best_model))

  expect_error(
    invisible(capture.output(
      fit <- lucid(G = G, Z = Z, Y = Y, lucid_model = "early", K = 2,
                  verbose_tune = FALSE, verbose = FALSE,
                  max_itr = 5, max_tot.itr = 15)
    )),
    NA
  )
  expect_s3_class(fit, "early_lucid")
})

test_that("estimate_lucid(lucid_model = 'parallel', max_itr = 0) returns a model, not a crash", {
  set.seed(6)
  n <- 60
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- list(matrix(rnorm(n * 3), n, 3), matrix(rnorm(n * 3), n, 3))
  Y <- matrix(rnorm(n), ncol = 1)

  fit <- tryCatch(
    suppressWarnings(suppressMessages(estimate_lucid(
      G = G, Z = Z, Y = Y, lucid_model = "parallel", family = "normal",
      K = c(2, 2), seed = 1, max_itr = 0, max_tot.itr = 5
    ))),
    error = function(e) e
  )
  expect_false(inherits(fit, "error"))
  expect_s3_class(fit, "lucid_parallel")
  # matches the early-model branch's own max_itr = 0 contract: runs one
  # iteration and warns rather than returning nothing.
  expect_equal(fit$em_control$n_iter, 1L)
})

test_that("get_selected_G()/get_selected_Z() accept a layer NAME on a named Z list", {
  set.seed(7)
  n <- 100
  G <- matrix(rnorm(n * 3), n, 3); colnames(G) <- paste0("g", 1:3)
  Z <- list(methylation = matrix(rnorm(n * 4), n, 4),
           proteomics = matrix(rnorm(n * 4), n, 4))
  Y <- matrix(rnorm(n), ncol = 1)

  fit <- suppressWarnings(suppressMessages(estimate_lucid(
    G = G, Z = Z, Y = Y, lucid_model = "parallel", family = "normal",
    K = c(2, 2), Rho_G = 0.1, seed = 1, max_itr = 15, max_tot.itr = 40
  )))

  by_name <- get_selected_G(fit, layer = "methylation")
  by_index <- get_selected_G(fit, layer = 1)
  expect_equal(unname(by_name), unname(by_index))

  z_by_name <- get_selected_Z(fit, layer = "proteomics")
  z_by_index <- get_selected_Z(fit, layer = 2)
  expect_equal(unname(z_by_name), unname(z_by_index))

  expect_error(get_selected_G(fit, layer = "not_a_layer"), "not found")
})

test_that("align_replicate_serial re-references a downstream stage when the upstream stage is lucid_parallel", {
  # Serial: stage 1 = parallel (2 layers), stage 2 = early. Every replicate
  # parameter's point estimate (t0) should land inside its own bootstrap CI --
  # including Stage 2's transition coefficients, which previously skipped
  # re-referencing entirely when stage 1 was a parallel submodel.
  set.seed(21)
  n <- 220
  xt <- rbinom(n, 1, 0.5)
  G <- cbind(g1 = (xt - 0.5) * 1.3 + rnorm(n, sd = 0.7), g2 = rnorm(n))
  mkZ <- function() {
    Z <- matrix(rnorm(n * 4), n, 4)
    Z[, 1] <- Z[, 1] + 3 * xt
    Z
  }
  Z1 <- list(mkZ(), mkZ())
  Z2 <- mkZ()
  Y <- as.integer((0.2 + 1.5 * xt + rnorm(n)) > 0)

  fit <- suppressWarnings(suppressMessages(estimate_lucid(
    G = G, Z = list(Z1, Z2), Y = matrix(Y, ncol = 1), lucid_model = "serial",
    K = list(list(2, 2), 2), seed = 1, max_itr = 30, max_tot.itr = 60, tol = 1e-3
  )))
  expect_s3_class(fit$submodel[[1]], "lucid_parallel")
  expect_s3_class(fit$submodel[[2]], "early_lucid")

  set.seed(99)
  b <- suppressWarnings(suppressMessages(
    boot_lucid(G = G, Z = list(Z1, Z2), Y = matrix(Y, ncol = 1), model = fit,
              R = 40, conf = 0.95)
  ))

  t0 <- b$bootstrap$t0
  tt <- b$bootstrap$t
  nm <- names(t0)
  stage2_idx <- grep("^Stage2", nm)
  expect_gt(length(stage2_idx), 0)

  a <- 0.025
  inside <- vapply(stage2_idx, function(j) {
    v <- tt[, j]; v <- v[is.finite(v)]
    if (length(v) < 5) return(NA)
    lo <- stats::quantile(v, a); hi <- stats::quantile(v, 1 - a)
    t0[j] >= lo - 1e-8 && t0[j] <= hi + 1e-8
  }, logical(1))
  expect_true(all(inside[!is.na(inside)]))
})

test_that("lucid()'s post-tuning refit skip reproduces a manual refit's result", {
  # Rho_G grid includes a positive penalty, but with a small, clean-signal
  # design the BIC-optimal candidate can land at Rho_G = 0 with every
  # exposure retained -- exercising the new refit-skip path. The returned
  # model must equal what an explicit unpenalized refit on the same data
  # would give (same K, full G/Z, Rho = 0, same seed via `...`).
  set.seed(31)
  n <- 150
  G <- matrix(rnorm(n * 2), n, 2); colnames(G) <- c("g1", "g2")
  Z <- matrix(rnorm(n * 4), n, 4); colnames(Z) <- paste0("z", 1:4)
  Y <- matrix(0.8 * G[, 1] + rnorm(n), ncol = 1)

  fit <- suppressWarnings(suppressMessages(
    lucid(G = G, Z = Z, Y = Y, lucid_model = "early", K = 2,
         Rho_G = c(0, 0.5), verbose_tune = FALSE, seed = 42,
         max_itr = 15, max_tot.itr = 40)
  ))
  expect_s3_class(fit, "early_lucid")

  if (all(fit$selection$selectG) && all(fit$selection$selectZ) &&
      isTRUE(all.equal(unlist(unname(fit$selection$Rho)), c(0, 0, 0)))) {
    manual <- suppressWarnings(suppressMessages(
      estimate_lucid(G = G, Z = Z, Y = Y, lucid_model = "early", K = 2,
                     Rho_G = 0, Rho_Z_Mu = 0, Rho_Z_Cov = 0, seed = 42,
                     max_itr = 15, max_tot.itr = 40)
    ))
    expect_equal(fit$res_Beta, manual$res_Beta, tolerance = 1e-8)
    expect_equal(fit$likelihood, manual$likelihood, tolerance = 1e-8)
  } else {
    succeed("winning candidate used a nonzero penalty or dropped a feature in this run; refit-skip path not exercised by this seed")
  }
})

test_that("summary_lucid_auxi() no longer silently drops boot.se for a parallel model", {
  set.seed(41)
  n <- 90
  G <- matrix(rnorm(n * 2), n, 2)
  Z <- list(matrix(rnorm(n * 3), n, 3), matrix(rnorm(n * 3), n, 3))
  Y <- matrix(rnorm(n), ncol = 1)
  fit <- suppressWarnings(suppressMessages(estimate_lucid(
    G = G, Z = Z, Y = Y, lucid_model = "parallel", family = "normal",
    K = c(2, 2), seed = 1, max_itr = 10, max_tot.itr = 25
  )))
  fake_boot_se <- list(beta = "placeholder")
  out <- LUCIDus:::summary_lucid_auxi(fit, boot.se = fake_boot_se)
  expect_identical(out$boot.se, fake_boot_se)
})
