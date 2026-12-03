skip_on_cran()

# After lucid()'s select -> unpenalized refit, summary() must report the
# selection in the feature space the user supplied (as get_selected_G()/
# get_selected_Z() do), not the refit model's own all-TRUE `select`. The early
# summary already did; the parallel and serial summaries printed "2 / 2" for a
# fit that had dropped four of six exposures.

sel_data <- function() {
  set.seed(2026); n <- 300
  G <- matrix(rnorm(n * 6), n, dimnames = list(NULL, paste0("g", 1:6)))
  x1 <- rbinom(n, 1, plogis(1.5 * G[, 1] - 1.5 * G[, 2]))
  x2 <- rbinom(n, 1, plogis(1.5 * G[, 2] + 1.2 * G[, 1]))
  xs <- rbinom(n, 1, plogis(-1.5 + 3 * x1))
  om <- function(x, tag) { m <- matrix(rnorm(n * 8), n); m[, 1:3] <- m[, 1:3] + 2 * x
    colnames(m) <- paste0(tag, 1:8); m }
  list(G = G, x1 = x1, x2 = x2, xs = xs, om = om,
       Yp = 0.8 * x1 - 0.6 * x2 + rnorm(n), Ys = 0.8 * xs + rnorm(n))
}
counts <- function(df) sum(df$Selected)

test_that("parallel summary reports lucid() selection in the original feature space", {
  d <- sel_data()
  invisible(capture.output(fit <- suppressWarnings(lucid(G = d$G,
    Z = list(d$om(d$x1, "a"), d$om(d$x2, "b")), Y = d$Yp, lucid_model = "parallel",
    K = list(2, 2), Rho_G = 0.1, Rho_Z_Mu = 15, seed = 1))))
  s <- summary_lucid(fit)
  sg <- get_selected_G(fit); sz <- get_selected_Z(fit)
  expect_equal(nrow(s$feature_selection$G), 6L)
  expect_equal(counts(s$feature_selection$G), sum(sg))
  expect_lt(counts(s$feature_selection$G), 6L)
  for (l in 1:2) {
    expect_equal(nrow(s$feature_selection$Z[[l]]), 8L)
    expect_equal(counts(s$feature_selection$Z[[l]]), sum(sz[[l]]))
  }
})

test_that("serial stage summaries report lucid() selection in the original feature space", {
  d <- sel_data()
  invisible(capture.output(fit <- suppressWarnings(lucid(G = d$G,
    Z = list(d$om(d$x1, "s1_"), d$om(d$xs, "s2_")), Y = d$Ys, lucid_model = "serial",
    K = list(2, 2), Rho_G = 0.1, Rho_Z_Mu = 15, seed = 1))))
  s <- summary_lucid(fit)
  sg <- get_selected_G(fit); sz <- get_selected_Z(fit)
  st1 <- s$stage_summary[[1]]$feature_selection
  expect_equal(nrow(st1$G), 6L)
  expect_equal(counts(st1$G), sum(sg))
  for (i in 1:2) {
    fz <- s$stage_summary[[i]]$feature_selection$Z
    expect_equal(nrow(fz), 8L)
    expect_equal(counts(fz), sum(unlist(sz[[i]])))
  }
})

test_that("the refit's BIC is unchanged by reporting the original-space selection", {
  d <- sel_data()
  invisible(capture.output(fit <- suppressWarnings(lucid(G = d$G,
    Z = list(d$om(d$x1, "a"), d$om(d$x2, "b")), Y = d$Yp, lucid_model = "parallel",
    K = list(2, 2), Rho_G = 0.1, Rho_Z_Mu = 15, seed = 1))))
  s <- summary_lucid(fit)
  bare <- fit; bare$selection <- NULL
  expect_equal(s$BIC, summary_lucid(bare)$BIC)
})
