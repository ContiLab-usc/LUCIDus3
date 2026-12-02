# A single-feature omics block is not a dataset LUCID can cluster: there is no
# multivariate profile to find structure in, and mclust switches to a
# univariate representation whose shapes the EM does not consume. Such a block
# is therefore REJECTED on input, and a penalty that would leave one is treated
# as a degenerate selection -- in both cases with a message that names the
# block, rather than the opaque "subscript out of bounds" (from mclustBIC) or
# "incorrect number of dimensions" (several EM iterations later) that used to
# reach the user through the "fails to converge" wrapper.
skip_on_cran()

test_that("a one-feature omics block is rejected, naming the block", {
  set.seed(1008)
  G <- matrix(stats::rnorm(240), nrow = 80)
  Y <- stats::rnorm(80)
  Z1 <- matrix(stats::rnorm(80), nrow = 80)
  Z4 <- matrix(stats::rnorm(320), nrow = 80)

  # early: the whole block
  expect_error(
    lucid(G = G, Z = Z1, Y = Y, lucid_model = "early", family = "normal", K = 2),
    "at least 2 features")
  # parallel and serial: whichever layer or stage is too narrow, named
  expect_error(
    lucid(G = G, Z = list(Z1, Z4), Y = Y, lucid_model = "parallel",
          family = "normal", K = list(2, 2)),
    "layer 1")
  expect_error(
    lucid(G = G, Z = list(Z4, Z1), Y = Y, lucid_model = "serial",
          family = "normal", K = list(2, 2)),
    "layer 2")
  # a named layer is reported by its name
  expect_error(
    lucid(G = G, Z = list(methyl = Z1, prot = Z4), Y = Y,
          lucid_model = "parallel", family = "normal", K = list(2, 2)),
    "methyl")
  # the message says what to do about it
  expect_error(
    lucid(G = G, Z = Z1, Y = Y, lucid_model = "early", family = "normal", K = 2),
    "must be a dataset")
  # and a two-feature block is accepted: 2 is the boundary, not an error
  expect_no_error(suppressWarnings(suppressMessages(
    lucid(G = G, Z = matrix(stats::rnorm(160), nrow = 80), Y = Y,
          lucid_model = "early", family = "normal", K = 2,
          seed = 1, max_itr = 15, max_tot.itr = 30))))
})

test_that("the rejection fires for a binary outcome and under missingness too", {
  set.seed(1008)
  G <- matrix(stats::rnorm(240), nrow = 80)
  Z1 <- matrix(stats::rnorm(80), nrow = 80)
  Z1[sample(80, 8), 1] <- NA
  expect_error(
    lucid(G = G, Z = Z1, Y = stats::rbinom(80, 1, 0.5), lucid_model = "early",
          family = "binary", K = 2),
    "at least 2 features")
})

test_that("a penalty leaving fewer than two omics features is degenerate, not fitted", {
  # min_keep = 2 for omics; exposures are not clustered, so 1 is fine there
  expect_warning(
    g <- LUCIDus:::.guard_empty_selection(c(TRUE, FALSE, FALSE),
                                          "omics feature in layer 1",
                                          min_keep = 2L),
    "Only 1 omics feature in layer 1 survived")
  expect_true(all(g$mask))          # fall back to the whole block
  expect_true(g$degenerate)         # and say so, rather than "nothing dropped"

  # zero survivors keeps the original wording
  expect_warning(
    g0 <- LUCIDus:::.guard_empty_selection(c(FALSE, FALSE), "omics feature in Z",
                                           min_keep = 2L),
    "No omics feature in Z survived")
  expect_true(g0$degenerate)

  # two survivors is enough, and must NOT warn or be marked degenerate
  g2 <- LUCIDus:::.guard_empty_selection(c(TRUE, TRUE, FALSE), "omics feature in Z",
                                         min_keep = 2L)
  expect_equal(g2$mask, c(TRUE, TRUE, FALSE))
  expect_false(g2$degenerate)

  # a single surviving EXPOSURE is fittable, so the default must not warn
  g1 <- LUCIDus:::.guard_empty_selection(c(TRUE, FALSE), "exposure (G) variable")
  expect_equal(g1$mask, c(TRUE, FALSE))
  expect_false(g1$degenerate)
})

test_that("a strong omics penalty refits on the full block instead of erroring", {
  # the shape R CMD check hit: a penalty strong enough that a layer would keep
  # one feature.  It must come back as a fitted model with a degenerate
  # selection recorded, not an error from deep in the EM.
  i <- 1008
  set.seed(i)
  G <- matrix(stats::rnorm(240), nrow = 80)
  Z <- list(Z1 = matrix(stats::rnorm(320), nrow = 80),
            Z2 = matrix(stats::rnorm(320), nrow = 80))
  Y <- stats::rnorm(80)
  f <- suppressWarnings(suppressMessages(
    lucid(G = G, Z = Z, Y = Y, K = list(2, 2), lucid_model = "parallel",
          family = "normal", Rho_Z_Mu = c(0, 20), seed = i,
          max_itr = 30, max_tot.itr = 60)))
  expect_s3_class(f, "lucid_parallel")
  expect_false(is.null(f$selection))
  # every block fitted has at least 2 features, and mu matches its data
  for (b in lab_mu_blocks(f)) {
    expect_gte(ncol(b$Z), 2L)
    expect_equal(ncol(b$mu), ncol(b$Z))
    expect_true(all(is.finite(b$mu)))
  }
})

test_that("a data.frame block is one block, not one block per column", {
  # a data.frame IS a list, so a validator that recurses into lists treats each
  # column as a separate one-feature block and rejects perfectly good input
  df <- as.data.frame(matrix(stats::rnorm(240), nrow = 80))
  expect_silent(LUCIDus:::check_omics_estimable(df, "Z"))
  expect_silent(LUCIDus:::check_omics_estimable(list(df, df), "Z"))
  # and the width rule still applies to the data.frame as a whole
  expect_error(
    LUCIDus:::check_omics_estimable(as.data.frame(matrix(stats::rnorm(80), ncol = 1)), "Z"),
    "at least 2 features")
  # a genuinely nested list of matrices is still walked per layer
  expect_error(
    LUCIDus:::check_omics_estimable(
      list(matrix(stats::rnorm(160), nrow = 80),
           matrix(stats::rnorm(80), nrow = 80)), "Z"),
    "layer 2")
})
