skip_on_cran()

# parallel = "snow" ships the fitting closure to socket workers. Arguments
# written as expressions on objects in the caller's workspace (G = d$G) used to
# reach the workers unevaluated, so every candidate failed with
# "object 'd' not found" (the 3.3.1 CRAN Windows pre-test error).

snow_ready <- function() {
  # Socket workers load the INSTALLED LUCIDus; it must be this version.
  inst <- tryCatch(as.character(utils::packageVersion("LUCIDus", lib.loc = .libPaths())),
                   error = function(e) NA_character_)
  identical(inst, as.character(getNamespaceVersion("LUCIDus")))
}

run_in_global <- function(expr, d) {
  # Evaluate a call whose arguments refer to `.snow_d` in the global
  # environment, exactly as a user script or vignette chunk would.
  assign(".snow_d", d, envir = globalenv())
  on.exit(rm(".snow_d", envir = globalenv()), add = TRUE)
  eval(expr, globalenv())
}

snow_data <- function() {
  list(G = sim_data$G[1:120, ], Z = sim_data$Z[1:120, ],
       Zp = list(sim_data$Z[1:120, 1:5], sim_data$Z[1:120, 6:10]),
       Y = sim_data$Y_normal[1:120], CoG = sim_data$Covariate[1:120, , drop = FALSE])
}

test_that("tune_lucid(parallel = 'snow') evaluates data arguments before dispatch (early)", {
  skip_if_not(snow_ready(), "installed LUCIDus differs from the loaded version")
  d <- snow_data()
  call <- function(par) bquote(suppressWarnings(LUCIDus::tune_lucid(
    G = .snow_d$G, Z = .snow_d$Z, Y = .snow_d$Y, CoG = .snow_d$CoG, CoY = .snow_d$CoG,
    family = "normal", lucid_model = "early", K = 2:3, max_itr = 6, max_tot.itr = 24,
    seed = 104, parallel = .(par), ncpus = 2L)))
  invisible(capture.output(snow <- run_in_global(call("snow"), d)))
  invisible(capture.output(seq <- run_in_global(call("no"), d)))
  expect_false(anyNA(snow$tune_list$BIC))
  expect_equal(snow$tune_list, seq$tune_list)
})

test_that("tune_lucid(parallel = 'snow') evaluates data arguments before dispatch (parallel)", {
  skip_if_not(snow_ready(), "installed LUCIDus differs from the loaded version")
  d <- snow_data()
  call <- function(par) bquote(suppressWarnings(LUCIDus::tune_lucid(
    G = .snow_d$G, Z = .snow_d$Zp, Y = .snow_d$Y, CoG = .snow_d$CoG,
    family = "normal", lucid_model = "parallel", K = list(2:3, 2), max_itr = 6,
    max_tot.itr = 24, seed = 104, parallel = .(par), ncpus = 2L)))
  invisible(capture.output(snow <- run_in_global(call("snow"), d)))
  invisible(capture.output(seq <- run_in_global(call("no"), d)))
  expect_false(anyNA(snow$tune_K$BIC))
  expect_equal(snow$tune_K, seq$tune_K)
})

test_that("boot_lucid(parallel = 'snow') gives valid replicates with global data", {
  skip_if_not(snow_ready(), "installed LUCIDus differs from the loaded version")
  d <- snow_data()
  invisible(capture.output(fit <- suppressWarnings(estimate_lucid(lucid_model = "early",
    G = d$G, Z = d$Z, Y = d$Y, CoG = d$CoG, CoY = d$CoG, K = 2, family = "normal", seed = 1))))
  d$fit <- fit
  invisible(capture.output(b <- run_in_global(quote(suppressWarnings(LUCIDus::boot_lucid(
    G = .snow_d$G, Z = .snow_d$Z, Y = .snow_d$Y, CoG = .snow_d$CoG, CoY = .snow_d$CoG,
    model = .snow_d$fit, R = 4, parallel = "snow", ncpus = 2L))), d)))
  expect_equal(b$boot_status$n_valid, 4)
})
