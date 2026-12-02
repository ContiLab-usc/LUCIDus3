# LUCIDus 3.3.1: serial LUCID fitting/bootstrap correctness and stability.
# Covers the audit findings fixed in 3.2.2 and merged into 3.3.1 (NEWS 3.3.1).

# Small serial simulator: S stages, each a parallel block of L layers (K = 2),
# a stage-1 dependence on G, own-layer transitions, Y on the last stage.
sim_serial_322 <- function(N = 200, S = 3, L = 3, p = 3, shift = 1.6, seed = 1,
                           early_stage = integer(0)) {
  set.seed(seed)
  G <- matrix(rnorm(N * 2), N, dimnames = list(NULL, c("g1", "g2")))
  lg <- function(e) 1 + rbinom(N, 1, plogis(e))
  X <- vector("list", S)
  Z <- vector("list", S)
  for (s in seq_len(S)) {
    nl <- if (s %in% early_stage) 1L else L
    X[[s]] <- lapply(seq_len(nl), function(l) {
      if (s == 1) lg(-0.3 + 1.2 * G[, 1 + (l %% 2)]) else
        lg(-1 + 2 * (X[[s - 1]][[min(l, length(X[[s - 1]]))]] == 2))
    })
    blocks <- lapply(seq_len(nl), function(l) {
      m <- matrix(rnorm(N * p), N)
      m[X[[s]][[l]] == 2, ] <- m[X[[s]][[l]] == 2, ] + shift
      colnames(m) <- paste0("s", s, "l", l, "f", seq_len(p))
      m
    })
    Z[[s]] <- if (s %in% early_stage) blocks[[1]] else blocks
  }
  K <- lapply(seq_len(S), function(s) if (s %in% early_stage) 2 else as.list(rep(2, L)))
  Y <- as.numeric(scale(0.6 * (X[[S]][[1]] == 2) + rnorm(N)))
  list(G = G, Z = Z, Y = Y, K = K, X = X)
}

quiet_fit <- function(...) {
  out <- NULL
  invisible(capture.output(out <- suppressWarnings(estimate_lucid(...))))
  out
}

# Force a relabel of stage 1 (layer `layer` if parallel) in a copy of `fit`,
# and apply the exactly-equivalent re-parameterisation to stage 2 -- what an
# independent refit with swapped labels would produce.
force_flip_stage1 <- function(fit, layer = 2L) {
  N <- fit$N
  rep_fit <- fit
  sm <- rep_fit$submodel[[1]]
  if (inherits(sm, "lucid_parallel")) {
    perms <- lapply(sm$K, seq_len)
    perms[[layer]] <- rev(perms[[layer]])
    rl <- relabel_parallel_parameters(sm$res_Beta$Beta, sm$res_Mu, sm$res_Sigma,
                                      sm$res_Gamma$Gamma, sm$z, as.integer(sm$K),
                                      sm$select$selectZ, permutations = perms)
    sm$res_Beta$Beta <- rl$Beta; sm$res_Mu <- rl$Mu; sm$res_Sigma <- rl$Sigma
    sm$z <- rl$r
    sm$inclusion.p <- lapply(seq_along(sm$K), function(i) compute_res_r(rl$r, N, i))
    col <- 1L + layer        # stage-2 column of this layer's cluster-2 PIP (K = 2)
  } else {
    rl <- relabel_early_parameters(sm$res_Beta, sm$res_Mu, sm$res_Sigma,
                                   sm$res_Gamma, sm$K, index = 2:1)
    colnames(rl$beta) <- colnames(sm$res_Beta); colnames(rl$mu) <- colnames(sm$res_Mu)
    sm$res_Beta <- rl$beta; sm$res_Mu <- rl$mu; sm$res_Sigma <- rl$sigma
    sm$res_Gamma <- rl$gamma; sm$inclusion.p <- sm$inclusion.p[, 2:1]
    col <- 2L
  }
  rep_fit$submodel[[1]] <- sm
  flip_rows <- function(B) {
    B <- as.matrix(B)
    rows <- if (all(B[1, ] == 0) && nrow(B) > 1) seq.int(2, nrow(B)) else seq_len(nrow(B))
    B[rows, 1] <- B[rows, 1] + B[rows, col]
    B[rows, col] <- -B[rows, col]
    B
  }
  sm2 <- rep_fit$submodel[[2]]
  if (inherits(sm2, "lucid_parallel")) {
    sm2$res_Beta$Beta <- lapply(sm2$res_Beta$Beta, flip_rows)
  } else {
    sm2$res_Beta <- flip_rows(sm2$res_Beta)
  }
  rep_fit$submodel[[2]] <- sm2
  rep_fit
}

test_that("3-stage all-parallel: a relabelled stage is aligned back exactly (incl. transitions)", {
  d <- sim_serial_322(N = 150, S = 3, seed = 11)
  fit <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                   family = "normal", useY = FALSE, max_itr = 60, seed = 1)
  ref <- extract_serial_boot_template(fit)$vector
  flipped <- force_flip_stage1(fit, layer = 2L)
  expect_gt(max(abs(extract_serial_boot_template(flipped)$vector - ref)), 0.1)
  aligned <- align_replicate_serial(flipped, fit, seq_len(fit$N))
  expect_equal(unname(extract_serial_boot_template(aligned)$vector), unname(ref),
               tolerance = 1e-8)
})

test_that("mixed topology (early -> parallel -> early): flips are aligned back exactly", {
  d <- sim_serial_322(N = 150, S = 3, seed = 12, early_stage = c(1L, 3L))
  fit <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                   family = "normal", useY = FALSE, max_itr = 60, seed = 1)
  ref <- extract_serial_boot_template(fit)$vector
  aligned <- align_replicate_serial(force_flip_stage1(fit), fit, seq_len(fit$N))
  expect_equal(unname(extract_serial_boot_template(aligned)$vector), unname(ref),
               tolerance = 1e-8)
})

test_that("useY = FALSE: clusters and labels do not depend on the attached outcome", {
  d <- sim_serial_322(N = 150, S = 2, seed = 13)
  f1 <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                  family = "normal", useY = FALSE, max_itr = 60, seed = 1)
  f2 <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = rev(d$Y), K = d$K,
                  family = "normal", useY = FALSE, max_itr = 60, seed = 1)
  expect_equal(f1$inclusion.p, f2$inclusion.p)
  expect_equal(lapply(f1$submodel, function(s) s$res_Beta$Beta),
               lapply(f2$submodel, function(s) s$res_Beta$Beta))
  # size ordering: cluster 1 (reference) is the larger cluster everywhere
  for (s in seq_along(f1$inclusion.p)) for (p in f1$inclusion.p[[s]]) {
    expect_gte(sum(p[, 1]), sum(p[, 2]))
  }
})

test_that("outcome_method: pip by default for useY = FALSE, with 3.1.0 coefficient names", {
  d <- sim_serial_322(N = 300, S = 2, seed = 14)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 80, seed = 1)
  expect_identical(f$outcome_method, "pip")
  expect_identical(names(f$submodel[[2]]$res_Gamma$fit$coefficients),
                   c("(Intercept)", "LC1", "LC2", "LC3"))
  expect_identical(names(f$res_Gamma$Gamma$coef)[2], "Layer1_LC2")
  # equals the regression of Y on the final stage's non-reference posteriors
  pip <- sapply(f$inclusion.p[[2]], function(p) p[, 2])
  expect_equal(unname(f$res_Gamma$Gamma$coef), unname(coef(lm(d$Y ~ pip))), tolerance = 1e-8)
  fw <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                  family = "normal", useY = FALSE, max_itr = 80, seed = 1,
                  outcome_method = "weighted")
  expect_identical(fw$outcome_method, "weighted")
  expect_error(quiet_fit(lucid_model = "early", G = d$G, Z = d$Z[[1]][[1]], Y = d$Y,
                         K = 2, useY = TRUE, outcome_method = "pip"), "only defined")
})

test_that("outcome_method = 'pip' recovers a cluster contrast the weighted M-step attenuates", {
  skip_on_cran()
  set.seed(21)
  N <- 1500
  G <- matrix(rnorm(N * 2), N)
  x <- 1 + rbinom(N, 1, plogis(G[, 1]))
  Z <- matrix(rnorm(N * 3), N); Z[x == 2, ] <- Z[x == 2, ] + 1.1   # fuzzy clusters
  Y <- 0.8 * (x == 2) + rnorm(N)
  fp <- quiet_fit(lucid_model = "early", G = G, Z = Z, Y = Y, K = 2, useY = FALSE, seed = 1)
  fw <- quiet_fit(lucid_model = "early", G = G, Z = Z, Y = Y, K = 2, useY = FALSE, seed = 1,
                  outcome_method = "weighted")
  # labels are size-ordered; orient the contrast to "true cluster 2 minus 1"
  orient <- sign(sum(fp$res_Mu[2, ] - fp$res_Mu[1, ]))
  est_p <- orient * fp$res_Gamma$beta[2]
  est_w <- orient * fw$res_Gamma$beta[2]
  expect_lt(abs(est_p - 0.8), 0.2)
  expect_lt(abs(est_w), abs(est_p))
})

test_that("warm start (init_model) returns the same solution", {
  d <- sim_serial_322(N = 150, S = 2, seed = 15)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 100, tol = 1e-5, seed = 1)
  w <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 100, tol = 1e-5, seed = 99,
                 init_model = f)
  expect_true(all(vapply(w$submodel, function(s) isTRUE(s$em_control$warm_start), logical(1))))
  expect_equal(unlist(lapply(w$inclusion.p, unlist)), unlist(lapply(f$inclusion.p, unlist)),
               tolerance = 1e-2)
  # a mismatched init_model is ignored with a warning
  e <- quiet_fit(lucid_model = "early", G = d$G, Z = d$Z[[1]][[1]], Y = d$Y, K = 2)
  expect_warning(invisible(capture.output(estimate_lucid(lucid_model = "early", G = d$G,
    Z = cbind(d$Z[[1]][[1]], d$Z[[1]][[2]]), Y = d$Y, K = 2, init_model = e))),
    "does not match")
})

test_that("Beta_ridge keeps separated assignment coefficients finite and flags separation", {
  set.seed(31)
  N <- 120
  x <- rep(1:2, each = N / 2)
  G <- cbind(g1 = x + rnorm(N, sd = 0.02), g2 = rnorm(N))       # separates the clusters
  Z <- matrix(rnorm(N * 3), N); Z[x == 2, ] <- Z[x == 2, ] + 3
  f0 <- NULL
  invisible(capture.output(w0 <- capture_warnings(
    f0 <- estimate_lucid(lucid_model = "early", G = G, Z = Z, Y = rnorm(N), K = 2,
                         useY = FALSE, seed = 1, max_itr = 50))))
  expect_true(isTRUE(f0$em_control$separation))
  expect_true(any(grepl("separation", w0)))
  fr <- quiet_fit(lucid_model = "early", G = G, Z = Z, Y = rnorm(N), K = 2,
                  useY = FALSE, seed = 1, max_itr = 50, Beta_ridge = 0.1)
  expect_lt(max(abs(fr$res_Beta[, -1])), max(abs(f0$res_Beta[, -1])))
  expect_lt(max(abs(fr$res_Beta[, -1])), 10)
  expect_identical(fr$Beta_ridge, 0.1)
  expect_error(estimate_lucid(lucid_model = "early", G = G, Z = Z, Y = rnorm(N), K = 2,
                              Beta_ridge = -1), "non-negative")
})

test_that("predict_lucid ignores Y for a useY = FALSE model", {
  d <- sim_serial_322(N = 120, S = 2, seed = 16)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 60, seed = 1)
  p1 <- NULL
  invisible(capture.output(p1 <- predict_lucid(f, G = d$G, Z = d$Z, Y = d$Y)))
  expect_equal(unlist(p1$inclusion.p), unlist(f$inclusion.p), tolerance = 1e-8)
})

test_that("single-stage serial summary does not fail", {
  d <- sim_serial_322(N = 100, S = 1, seed = 17)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", max_itr = 40, seed = 1)
  s <- summary_lucid(f)
  expect_s3_class(s, "sumlucid_serial")
  expect_length(s$transition$labels, 1)
})

test_that("boot_lucid (serial): t0 is the model, fixed resamples, stability, tidy table", {
  skip_on_cran()
  d <- sim_serial_322(N = 120, S = 3, seed = 18)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 60, seed = 1)
  set.seed(5)
  idx <- replicate(3, sample(120, replace = TRUE), simplify = FALSE)
  set.seed(7)
  b <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = f,
                                   boot_indices = idx, boot_n_starts = 1))
  expect_equal(unname(b$bootstrap$t0), unname(extract_serial_boot_template(f)$vector))
  expect_identical(b$bootstrap$indices, idx)
  expect_equal(b$bootstrap$R, 3L)
  expect_true(all(c("units", "replicates", "mode_switch_rate") %in% names(b$stability)))
  expect_equal(nrow(b$stability$units), 9)
  expect_true(all(is.finite(b$stability$units$ari_mean)))
  expect_true(all(b$stability$units$ari_mean <= 1))
  tab <- boot_lucid_table(b, f, stage_names = c("t1", "t2", "t3"),
                          layer_names = c("Sp", "Pa", "Me"))
  expect_true(all(c("Stage", "Layer", "Block", "Term", "Estimate", "n_boot", "CI_low",
                    "CI_high", "same_sign", "CI_excl_0") %in% names(tab)))
  expect_setequal(unique(tab$Block), c("Beta (X ~ G)", "mu_diff (cl2 - cl1)",
                                       "cluster-2 size", "Gamma (Y ~ X)"))
  expect_true(all(c("t1_Me", "t2_Sp") %in% tab$Term))
  expect_true(all(c("t3_Sp", "t3_Pa", "t3_Me") %in% tab$Term[tab$Block == "Gamma (Y ~ X)"]))
  # same resamples and seed => identical draws, and core count does not matter
  set.seed(7)
  b2 <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = f,
                                    boot_indices = idx, boot_n_starts = 1))
  expect_equal(b$bootstrap$t, b2$bootstrap$t)
  skip_on_os("windows")
  set.seed(7)
  b3 <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = f,
                                    boot_indices = idx, boot_n_starts = 1, ncores = 2))
  expect_equal(b$bootstrap$t, b3$bootstrap$t)
  # summary with the bootstrap still prints
  expect_no_error(capture.output(print(summary_lucid(f, boot.se = b))))
})

test_that("boot_lucid (parallel and early): t0 is the model and the table works", {
  skip_on_cran()
  d <- sim_serial_322(N = 120, S = 1, seed = 19)
  fp <- quiet_fit(lucid_model = "parallel", G = d$G, Z = d$Z[[1]], Y = d$Y,
                  K = c(2, 2, 2), family = "normal", max_itr = 60, seed = 1, n_starts = 2)
  bp <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z[[1]], Y = d$Y, model = fp, R = 2))
  tmpl <- extract_parallel_boot_vector(fp, dimG = 2, dimZ = rep(3, 3),
                                       Gnames_exposure = colnames(d$G))
  expect_equal(unname(bp$bootstrap$t0), unname(tmpl))
  expect_true(nrow(boot_lucid_table(bp, fp)) > 0)
  fe <- quiet_fit(lucid_model = "early", G = d$G, Z = d$Z[[1]][[1]], Y = d$Y, K = 2,
                  max_itr = 60, seed = 1)
  be <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z[[1]][[1]], Y = d$Y, model = fe, R = 2,
                                    boot_init = "default"))
  te <- boot_lucid_table(be, fe)
  expect_true(all(c("Beta (X ~ G)", "Gamma (Y ~ X)") %in% te$Block))
})

# ---- 3.3.1 merge: interplay with the 3.3.0 features --------------------------

test_that("3.3.1: labels are outcome-independent under the default 'auto' geometry", {
  skip_on_cran()
  d <- sim_serial_322(N = 150, S = 2, seed = 31)
  fit_y <- function(y) quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = y,
                                 K = d$K, family = "normal", useY = FALSE,
                                 max_itr = 60, seed = 2)
  set.seed(3)
  ys <- list(d$Y, -d$Y, rnorm(150))
  fits <- lapply(ys, fit_y)
  for (f in fits[-1]) {
    for (s in 1:2) {
      expect_equal(f$submodel[[s]]$inclusion.p, fits[[1]]$submodel[[s]]$inclusion.p)
      expect_equal(f$submodel[[s]]$init_omic.data.model,
                   fits[[1]]$submodel[[s]]$init_omic.data.model)
    }
  }
  # the resolved geometry is a concrete mclust name, never "auto"
  geo <- unlist(lapply(fits[[1]]$submodel, `[[`, "init_omic.data.model"))
  expect_false(any(geo == "auto"))
})

test_that("3.3.1: boot_lucid parallel = 'multicore' equals ncores, and boot_status is kept", {
  skip_on_cran()
  skip_on_os("windows")
  d <- sim_serial_322(N = 100, S = 2, seed = 32)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 40, seed = 1)
  set.seed(9)
  idx <- replicate(3, sample(100, replace = TRUE), simplify = FALSE)
  set.seed(1); b1 <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = f,
                                                 boot_indices = idx, ncores = 2))
  set.seed(1); b2 <- suppressWarnings(boot_lucid(G = d$G, Z = d$Z, Y = d$Y, model = f,
                                                 boot_indices = idx,
                                                 parallel = "multicore", ncpus = 2))
  expect_equal(b1$bootstrap$t, b2$bootstrap$t)
  expect_equal(b1$boot_status$R, 3L)
  expect_true(b1$boot_status$n_valid >= 1L)
  expect_identical(b1$conf, 0.95)
})

test_that("3.3.1: plot() draws a serial model fitted with the pip outcome model", {
  skip_on_cran()
  d <- sim_serial_322(N = 100, S = 2, seed = 33)
  f <- quiet_fit(lucid_model = "serial", G = d$G, Z = d$Z, Y = d$Y, K = d$K,
                 family = "normal", useY = FALSE, max_itr = 40, seed = 1)
  expect_identical(f$outcome_method, "pip")
  expect_no_error(suppressWarnings(plot(f)))
})

test_that("3.3.1: lucid() selection refit keeps useY, Beta_ridge and outcome_method", {
  skip_on_cran()
  d <- sim_serial_322(N = 150, S = 1, L = 1, seed = 34, early_stage = 1)
  G <- cbind(d$G, matrix(rnorm(300), 150, dimnames = list(NULL, c("g3", "g4"))))
  suppressWarnings(invisible(capture.output(
    f <- lucid(G = G, Z = d$Z[[1]], Y = d$Y, lucid_model = "early", K = 2,
               Rho_G = 0.01, useY = FALSE, Beta_ridge = 0.05, seed = 1)
  )))
  expect_false(f$useY)
  expect_identical(f$Beta_ridge, 0.05)
  expect_identical(f$outcome_method, "pip")
})
