# A penalty large enough to retain too little to fit is handled by refitting on
# the whole block.  That is sound, but it leaves the RECORDED mask describing
# what the penalty did rather than what the model used -- all FALSE for a fit
# that used every feature.  Until 3.3.0 nothing surfaced that, and reading the
# all-TRUE *fallback* mask of an older build as if it were a selection is what
# produced the (incorrect) "Rho_G -> lambda is non-monotone" finding in the
# 3.3.0 report.  These tests pin both halves: the mapping IS monotone, and a
# degenerate selection is now impossible to miss.
skip_on_cran()

deg_inputs <- function(n = 300) {
  list(G = sim_data$G[seq_len(n), , drop = FALSE],
       Z = sim_data$Z[seq_len(n), , drop = FALSE],
       Y = sim_data$Y_normal[seq_len(n), , drop = FALSE])
}

deg_fit <- function(rho_g, d = deg_inputs()) {
  suppressWarnings(suppressMessages(
    lucid(G = d$G, Z = d$Z, Y = d$Y, lucid_model = "early", family = "normal",
          K = 2, Rho_G = rho_g, seed = 1008, max_itr = 30, max_tot.itr = 60)))
}

test_that("exposure selection is monotone in Rho_G, and zeros are flagged degenerate", {
  rhos <- c(0.01, 0.05, 0.2)
  n_sel <- integer(0)
  for (rho in rhos) {
    f <- deg_fit(rho)
    sel <- f$selection$selectG
    n_sel <- c(n_sel, sum(sel))
    if (sum(sel) == 0L) {
      # nothing survived -> the fallback fired, and it must be recorded as such
      expect_true(isTRUE(f$selection$degenerate_G), info = paste("Rho_G", rho))
      # ... and the fit really did use every exposure, which is the contradiction
      # the reporting now has to explain
      expect_equal(ncol(f$res_Beta) - 1L, length(sel), info = paste("Rho_G", rho))
    } else {
      expect_false(isTRUE(f$selection$degenerate_G), info = paste("Rho_G", rho))
    }
  }
  # a heavier penalty can never retain MORE exposures
  expect_true(all(diff(n_sel) <= 0L),
              info = paste("counts:", paste(n_sel, collapse = ",")))
})

test_that("a degenerate exposure selection warns, is attributed, and names the ceiling", {
  f <- deg_fit(0.2)
  skip_if_not(isTRUE(f$selection$degenerate_G),
              "Rho_G = 0.2 did not zero every exposure on this data")

  expect_warning(v <- get_selected_G(f), "degenerate")
  expect_warning(get_selected_G(f), "refit on ALL of them")
  # the ceiling comes from glmnet's own lambda path, so it must be a real number
  # strictly below the penalty that zeroed everything
  expect_true(is.finite(f$selection$ceiling_G))
  expect_lt(f$selection$ceiling_G, 0.2)
  expect_warning(get_selected_G(f), "largest penalty that retains anything")

  v <- suppressWarnings(get_selected_G(f))
  expect_true(isTRUE(attr(v, "degenerate")))
  expect_length(v, ncol(f$res_Beta) - 1L)

  # summary() says it too, since the printed counts are the misleading part
  out <- capture.output(summary(f))
  expect_true(any(grepl("DEGENERATE", out)))
  expect_true(any(grepl("describe the penalty, not the fitted model", out)))
})

test_that("a non-degenerate penalized fit neither warns nor is flagged", {
  f <- deg_fit(0.01)
  skip_if_not(sum(f$selection$selectG) > 0,
              "Rho_G = 0.01 unexpectedly zeroed every exposure")
  expect_false(isTRUE(f$selection$degenerate_G))
  expect_silent(v <- get_selected_G(f))
  expect_null(attr(v, "degenerate"))
  out <- capture.output(summary(f))
  expect_false(any(grepl("DEGENERATE", out)))
})

test_that("the omics record says WHICH block was degenerate, not merely that one was", {
  set.seed(1008)
  G <- matrix(stats::rnorm(240), nrow = 80)
  Z <- list(Z1 = matrix(stats::rnorm(320), nrow = 80),
            Z2 = matrix(stats::rnorm(320), nrow = 80))
  Y <- stats::rnorm(80)
  f <- suppressWarnings(suppressMessages(
    lucid(G = G, Z = Z, Y = Y, K = list(2, 2), lucid_model = "parallel",
          family = "normal", Rho_Z_Mu = c(0, 20), seed = 1008,
          max_itr = 30, max_tot.itr = 60)))

  blocks <- f$selection$degenerate_Z_blocks
  expect_false(is.null(blocks))
  expect_length(blocks, length(f$selection$selectZ))      # mirrors selectZ
  # the scalar must agree with the per-block record it summarises
  expect_equal(isTRUE(f$selection$degenerate_Z),
               any(unlist(blocks), na.rm = TRUE))

  # asking for a clean layer must not warn about a degenerate sibling
  for (i in seq_along(blocks)) {
    if (isTRUE(blocks[[i]])) {
      expect_warning(get_selected_Z(f, layer = i), paste0("layer ", i))
    } else {
      expect_silent(get_selected_Z(f, layer = i))
    }
  }
})

test_that("the empty-selection guard respects min_keep and reports a ceiling", {
  # exposures: one survivor is fittable
  g <- LUCIDus:::.guard_empty_selection(c(TRUE, FALSE), "exposure (G) variable")
  expect_false(g$degenerate)
  expect_equal(g$what, "exposure (G) variable")

  # omics: one survivor is not
  expect_warning(
    g2 <- LUCIDus:::.guard_empty_selection(c(TRUE, FALSE, FALSE), "omics feature in Z",
                                           min_keep = 2L),
    "Only 1")
  expect_true(g2$degenerate)
  expect_length(g2$mask, 3L)          # fallback covers the ORIGINAL width
  expect_true(all(g2$mask))

  # the ceiling, when known, is named in the message
  expect_warning(
    LUCIDus:::.guard_empty_selection(c(FALSE, FALSE), "exposure (G) variable",
                                     ceiling = 0.1318),
    "about 0.132")
  # and when unknown, no half-finished sentence is emitted
  w <- tryCatch(LUCIDus:::.guard_empty_selection(c(FALSE, FALSE), "x"),
                warning = function(e) conditionMessage(e))
  expect_false(grepl("largest penalty", w))

  # a zero-length mask is not a degenerate selection, it is no selection at all
  g3 <- LUCIDus:::.guard_empty_selection(logical(0), "x", min_keep = 2L)
  expect_false(g3$degenerate)
})

test_that("the exposure ceiling is glmnet's lambda_max, and never breaks a fit", {
  set.seed(5)
  G <- matrix(stats::rnorm(200 * 4), nrow = 200)
  r <- cbind(stats::runif(200)); r <- cbind(r, 1 - r)
  ceil <- LUCIDus:::.penalty_ceiling_G(G, r)
  ref <- max(glmnet::glmnet(G, r, family = "multinomial")$lambda)
  expect_equal(ceil, ref, tolerance = 1e-12)

  # a list (parallel, one G -> X model per layer) reports the largest
  expect_equal(LUCIDus:::.penalty_ceiling_G(G, list(r, r)), ref, tolerance = 1e-12)

  # diagnostics must degrade to NA rather than erroring: this only ever feeds a
  # warning message
  expect_true(is.na(LUCIDus:::.penalty_ceiling_G(G, NULL)))
  expect_true(is.na(suppressWarnings(
    LUCIDus:::.penalty_ceiling_G(G, matrix(NA_real_, nrow = 200, ncol = 2)))))
})

test_that("degenerate block labels name layers and stages", {
  expect_equal(LUCIDus:::.degenerate_block_labels(list(Z1 = FALSE, Z2 = TRUE)), "Z2")
  expect_equal(LUCIDus:::.degenerate_block_labels(list(FALSE, TRUE)), "block 2")
  # a serial stage that is itself parallel nests one level deeper
  expect_equal(
    LUCIDus:::.degenerate_block_labels(list(S1 = list(FALSE, TRUE), S2 = FALSE)),
    "S1 layer 2")
  expect_equal(LUCIDus:::.degenerate_block_labels(NULL), "")
  expect_equal(LUCIDus:::.degenerate_block_labels(list(FALSE, FALSE)), "")
})

test_that("exposure names stay aligned when CoG covariates are present", {
  # var.names$Gnames is c(Gnames, CoGnames) while selectG covers only the
  # exposures, so the accessor must take the leading names, not all of them
  d <- deg_inputs(300)
  CoG <- matrix(stats::rnorm(nrow(d$G) * 2), nrow = nrow(d$G),
                dimnames = list(NULL, c("age", "sex")))
  f <- suppressWarnings(suppressMessages(
    lucid(G = d$G, Z = d$Z, Y = d$Y, CoG = CoG, lucid_model = "early",
          family = "normal", K = 2, Rho_G = 0.01, seed = 1008,
          max_itr = 25, max_tot.itr = 50)))
  v <- suppressWarnings(get_selected_G(f))
  expect_equal(length(v), ncol(d$G))
  expect_false(any(c("age", "sex") %in% names(v)))
})

test_that("Mstep_G guards too-few exposures and returns reference-coded beta", {
  set.seed(3)
  G1 <- matrix(stats::rnorm(100), ncol = 1)
  r <- cbind(stats::runif(100)); r <- cbind(r, 1 - r)
  # selection needs at least two exposures to be meaningful
  expect_error(LUCIDus:::Mstep_G(G1, r, selectG = TRUE, penalty = 0.01,
                                 dimG = 1L, dimCoG = 0L, K = 2L),
               "At least 2 exposure")

  # The lasso branch returns glmnet's SYMMETRIC parameterization (every class
  # gets coefficients) while the unpenalized branch returns reference coding
  # with a zero first row.  relabel_early_parameters() rebases, so whichever
  # branch ran, the reported beta has an exactly-zero reference row.
  G4 <- matrix(stats::rnorm(400), ncol = 4)
  for (sel in c(TRUE, FALSE)) {
    b <- LUCIDus:::Mstep_G(G4, r, selectG = sel, penalty = 0.01,
                           dimG = 4L, dimCoG = 0L, K = 2L)
    expect_equal(dim(b), c(2L, 5L), info = paste("selectG =", sel))
    reb <- LUCIDus:::relabel_early_parameters(
      beta = b, mu = matrix(0, 2, 2), sigma = array(diag(2), c(2, 2, 2)),
      gamma = list(beta = c(0, 1), sigma = 1), K = 2L, index = c(1L, 2L))
    expect_true(all(reb$beta[1, ] == 0), info = paste("selectG =", sel))
  }
})
