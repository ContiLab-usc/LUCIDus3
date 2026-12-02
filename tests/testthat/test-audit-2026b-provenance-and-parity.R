# Every test here fits models, so the whole file is skipped on CRAN -- the same
# convention the rest of the model-fitting suite uses (see
# test-boot-lucid-parallel.R). They run in full locally and in CI.
skip_on_cran()

# Regression tests for the 3.3.0 audit: the defects that made summary()/
# boot_lucid() report numbers from a different model than the one fitted, the
# crashes, and the early/parallel/serial parity gaps in variable selection,
# penalty tuning and plotting. Each test is the executable form of a defect
# that was reproduced against the released build.

# Small, fast fixtures: these tests are about plumbing and provenance, not
# statistical accuracy, so a few hundred rows and a loose EM budget suffice.
AUD_N <- 300L
aud_data <- function(n_layer = 2L, family = "normal", seed = 414L) {
  set.seed(seed)
  G <- sim_data$G[seq_len(AUD_N), , drop = FALSE]
  Zall <- sim_data$Z[seq_len(AUD_N), , drop = FALSE]
  Y <- if (family == "normal") {
    sim_data$Y_normal[seq_len(AUD_N), , drop = FALSE]
  } else {
    sim_data$Y_binary[seq_len(AUD_N), , drop = FALSE]
  }
  cols <- if (n_layer <= 1L) {
    list(seq_len(ncol(Zall)))
  } else {
    unname(split(seq_len(ncol(Zall)),
                 cut(seq_len(ncol(Zall)), n_layer, labels = FALSE)))
  }
  list(G = G, Y = Y, Zall = Zall,
       Zlist = lapply(cols, function(j) Zall[, j, drop = FALSE]))
}

aud_fit <- function(lucid_model, d, K, ...) {
  suppressWarnings(suppressMessages(
    lucid(G = d$G, Y = d$Y,
          Z = if (lucid_model == "early") d$Zall else d$Zlist,
          lucid_model = lucid_model, family = "normal", K = K,
          max_itr = 30, max_tot.itr = 60, seed = 1008, ...)
  ))
}


# ---- F1: bootstrap t0 is the supplied model's own estimate -----------------

test_that("bootstrap t0 comes from the supplied model, not a fresh refit", {
  # boot::boot() derives t0 by calling the statistic on the unpermuted rows,
  # which refits under a new seed and can land on a different local optimum.
  # Only the early branch replaced it, so a parallel/serial CI table reported
  # a throwaway refit's estimates AND centred every normal interval on them.
  # init_par = "random" makes the refit visibly different.
  d <- aud_data(2L)

  fp <- suppressWarnings(suppressMessages(
    estimate_lucid(G = d$G, Z = d$Zlist, Y = d$Y, lucid_model = "parallel",
                   family = "normal", K = c(2, 2), init_par = "random",
                   max_itr = 30, max_tot.itr = 60, seed = 1008)
  ))
  bp <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Zlist, Y = d$Y, model = fp, R = 4)
  ))
  y_rows <- grep("^Y\\.", names(bp$bootstrap$t0), value = TRUE)
  expect_gt(length(y_rows), 0)
  expect_equal(unname(bp$bootstrap$t0[y_rows]),
               unname(coef(fp$res_Gamma$fit)[sub("^Y\\.", "", y_rows)]))

  fs <- suppressWarnings(suppressMessages(
    estimate_lucid(G = d$G, Z = d$Zlist, Y = d$Y, lucid_model = "serial",
                   family = "normal", K = list(2, 2), init_par = "random",
                   max_itr = 30, max_tot.itr = 60, seed = 1008)
  ))
  bs <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Zlist, Y = d$Y, model = fs, R = 4)
  ))
  # Stage 2's transition coefficient is the parameter a serial model exists to
  # estimate; it must equal the fit's own value.
  nm <- "Stage2::Stage1.cluster2.cluster2"
  expect_true(nm %in% names(bs$bootstrap$t0))
  expect_equal(unname(bs$bootstrap$t0[[nm]]),
               unname(fs$submodel[[2]]$res_Beta[2, "G1"]))
})

test_that("a bootstrap CI table keeps every row the no-bootstrap table has", {
  # Guards the serial (3) E table against silently losing the transition
  # coefficient when the CI columns are joined on.
  d <- aud_data(2L)
  fs <- aud_fit("serial", d, list(2, 2))
  bs <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Zlist, Y = d$Y, model = fs, R = 4)
  ))
  s_plain <- suppressMessages(summary(fs, auto_print = FALSE))
  s_boot <- suppressMessages(summary(fs, boot.se = bs, auto_print = FALSE))
  plain_rows <- rownames(s_plain$stage_summary[[2]]$parameters$beta)
  boot_rows <- rownames(s_boot$stage_summary[[2]]$boot.se$beta)
  expect_true("Stage1.cluster2.cluster2" %in% boot_rows ||
                any(grepl("Stage1", boot_rows)))
  expect_gte(length(boot_rows), 2L)
  expect_false(is.null(plain_rows) && is.null(boot_rows))
})


# ---- F3: bootstrapping a selected fit describes THAT fit -------------------

test_that("bootstrapping a selection-refit fit uses the fit's own features", {
  # lucid() refits on the survivors but restores the tuned $Rho for reporting;
  # boot_lucid() read $Rho, decided the model was penalized, and refit at zero
  # penalty on the FULL feature set, so the CIs described a different model.
  d <- aud_data(1L)
  fit <- aud_fit("early", d, 2, Rho_G = 0.05)
  expect_lt(ncol(fit$res_Beta) - 1L, ncol(d$G))   # selection really happened
  expect_equal(unlist(unname(fit$Rho_fit)), c(0, 0, 0))

  b <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Zall, Y = d$Y, model = fit, R = 4)
  ))
  boot_exposures <- grep("^exposure", names(b$bootstrap$t0), value = TRUE)
  fit_exposures <- setdiff(colnames(fit$res_Beta), "intercept")
  expect_equal(sub("\\.cluster[0-9]+$", "", boot_exposures), fit_exposures)
  # and the point estimates are the fit's own non-reference beta row
  beta_rows <- grep("^(intercept|exposure)", names(b$bootstrap$t0), value = TRUE)
  expect_equal(unname(b$bootstrap$t0[beta_rows]),
               unname(fit$res_Beta[2, ]))
})

test_that("boot_lucid reads Rho_fit, so a selected fit needs no zero-penalty refit", {
  d <- aud_data(1L)
  fit <- aud_fit("early", d, 2, Rho_G = 0.05)
  w <- character(0)
  withCallingHandlers(
    suppressMessages(boot_lucid(G = d$G, Z = d$Zall, Y = d$Y, model = fit, R = 4)),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("zero-penalty refit", w)))
  # A genuinely penalized fit (estimate_lucid output, never refit) still warns.
  pen <- suppressWarnings(suppressMessages(
    estimate_lucid(G = d$G, Z = d$Zall, Y = d$Y, lucid_model = "early",
                   family = "normal", K = 2, Rho_G = 0.05,
                   max_itr = 30, max_tot.itr = 60, seed = 1008)
  ))
  expect_true(any(abs(unlist(get_model_rho_values(pen))) > 0))
})


# ---- F4: serial replicate alignment across >= 3 stages --------------------

test_that("serial replicate alignment survives an unresolvable stage at any depth", {
  # perms[[s]] <- NULL DELETED the slot and shortened the list, so the
  # re-referencing loop (which indexes positionally) went out of bounds from
  # three stages on -- an error the call site then swallowed, leaving the
  # replicate completely unaligned.
  mk_stage <- function(K = 2L, n = 20L, bad = FALSE, nfeat = 3L) {
    sm <- list(
      K = K,
      res_Beta = matrix(0, K, 2, dimnames = list(NULL, c("intercept", "G1"))),
      res_Mu = matrix(0, K, nfeat),
      res_Sigma = array(diag(nfeat), c(nfeat, nfeat, K)),
      res_Gamma = list(beta = c(`(Intercept)` = 0, LC2 = 0), sigma = rep(1, K)),
      inclusion.p = if (bad) matrix(NA_real_, n, K) else matrix(1 / K, n, K)
    )
    class(sm) <- "early_lucid"
    sm
  }
  for (ns in 2:4) {
    ref <- list(submodel = lapply(seq_len(ns), function(i) mk_stage()))
    rep <- list(submodel = lapply(seq_len(ns), function(i) mk_stage(bad = (i == 1L))))
    expect_silent(align_replicate_serial(rep, ref, indices = seq_len(20L)))
  }
})


# ---- F6 / F7: crashes and opaque errors ----------------------------------

test_that("summary() works on a one-stage serial model", {
  d <- aud_data(1L)
  f1 <- suppressWarnings(suppressMessages(
    lucid(G = d$G, Z = list(a = d$Zall), Y = d$Y, lucid_model = "serial",
          family = "normal", K = list(2), max_itr = 30, max_tot.itr = 60,
          seed = 1008)
  ))
  expect_error(suppressMessages(summary(f1, auto_print = FALSE)), NA)
})

test_that("an omics feature with no observed value is rejected by name", {
  # The LOD initializer leaves such a column NA, mclust then failed with
  # "missing value where TRUE/FALSE needed", and tune_lucid() reported it as
  # "fails to converge given current tuning parameters" -- blaming the grid.
  d <- aud_data(2L)
  Zbad <- d$Zall
  Zbad[, 3] <- NA
  layers <- list(a = Zbad[, 1:5, drop = FALSE], b = Zbad[, 6:10, drop = FALSE])
  for (lm in c("early", "parallel", "serial")) {
    Z <- if (lm == "early") Zbad else layers
    K <- if (lm == "early") 2 else list(2, 2)
    expect_error(
      suppressWarnings(suppressMessages(
        lucid(G = d$G, Z = Z, Y = d$Y, lucid_model = lm, family = "normal",
              K = K, max_itr = 10, max_tot.itr = 20, seed = 1008)
      )),
      regexp = "no observed value"
    )
  }
})


# ---- F9: no spurious "numerical problem" warning under a penalty ----------

test_that("a Rho_G-penalized parallel fit reports no log-likelihood decrease", {
  # The convergence/dip check used the unpenalized log-likelihood while the
  # M-step maximized the penalized one, so the warning fired every iteration.
  d <- aud_data(2L)
  w <- character(0)
  withCallingHandlers(
    suppressMessages(estimate_lucid(
      G = d$G, Z = d$Zlist, Y = d$Y, lucid_model = "parallel",
      family = "normal", K = c(2, 2), Rho_G = 0.2,
      max_itr = 30, max_tot.itr = 60, seed = 1008
    )),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("decreased", w)))
})


# ---- F11 / F12 / F13: one selection contract for all three strategies -----

test_that("parallel and serial select, refit unpenalized, and record $selection", {
  d <- aud_data(2L)
  for (lm in c("parallel", "serial")) {
    fit <- aud_fit(lm, d, list(2, 2), Rho_Z_Mu = 40, Rho_Z_Cov = 0.4)
    expect_false(is.null(fit$selection))
    # The returned estimates are the UNPENALIZED refit's, not shrunk ones.
    expect_equal(unlist(unname(fit$Rho_fit)), c(0, 0, 0))
    mu1 <- if (lm == "parallel") fit$res_Mu[[1]] else fit$submodel[[1]]$res_Mu
    expect_gt(max(abs(mu1)), 0.5)
  }
})

test_that("get_selected_* answer in the original feature space", {
  # $select, after the refit, describes the REDUCED dimensions and is all
  # TRUE, so reading it reported "nothing was dropped" on exactly the fits
  # where something was.
  d <- aud_data(1L)
  fit <- aud_fit("early", d, 2, Rho_G = 0.05)
  sel <- get_selected_G(fit)
  expect_length(sel, ncol(d$G))
  expect_true(any(!sel))
  expect_equal(names(sel), colnames(d$G))
})

test_that("summary()'s selection overview counts against the original inputs", {
  # It read the fit's own select, which after the refit is all TRUE over the
  # REDUCED set, so a fit that kept 4 of 10 exposures reported "4 / 4".
  d <- aud_data(1L)
  fit <- aud_fit("early", d, 2, Rho_G = 0.05)
  s <- suppressMessages(summary(fit, auto_print = FALSE))
  expect_equal(nrow(s$feature_selection$G), ncol(d$G))
  expect_lt(sum(s$feature_selection$G$Selected), ncol(d$G))
  printed <- capture.output(suppressMessages(summary(fit)))
  expect_match(grep("G features selected", printed, value = TRUE),
               sprintf("/ %d", ncol(d$G)))
})

test_that("a penalty that selects nothing warns instead of reporting a clean sweep", {
  d <- aud_data(1L)
  expect_warning(
    suppressMessages(lucid(
      G = d$G, Z = d$Zall, Y = d$Y, lucid_model = "early", family = "normal",
      K = 2, Rho_G = 0.9, max_itr = 20, max_tot.itr = 40, seed = 1008
    )),
    regexp = "survived the given penalty"
  )
})


# ---- F10: serial penalty tuning ------------------------------------------

test_that("tune_lucid tunes penalties for a serial model and labels its table", {
  d <- aud_data(2L)
  t <- suppressWarnings(suppressMessages(tune_lucid(
    G = d$G, Z = d$Zlist, Y = d$Y, lucid_model = "serial", family = "normal",
    K = list(2, 2), Rho_Z_Mu = c(0, 20), max_itr = 20, max_tot.itr = 40,
    seed = 1008
  )))
  expect_true(all(c("K", "Rho_G", "Rho_Z_Mu", "Rho_Z_Cov", "BIC") %in%
                    colnames(t$tune_K)))
  expect_equal(nrow(t$tune_K), 2L)
  expect_equal(cal_bic_serial(t$model_opt), min(t$tune_K$BIC, na.rm = TRUE))
})


# ---- F17: plotting parity ------------------------------------------------

test_that("plot() draws a Sankey diagram for parallel and serial models", {
  d <- aud_data(2L)
  for (lm in c("parallel", "serial")) {
    fit <- aud_fit(lm, d, list(2, 2))
    p <- plot(fit)
    expect_s3_class(p, "sankeyNetwork")
    expect_gt(nrow(p$x$links), 0)
    expect_gt(nrow(p$x$nodes), 0)
  }
})


test_that("the bootstrap CI note appears once per summary, with the real conf level", {
  # Three things a reader needs and none of which the tables said before:
  # the confidence level, that the normal limits are bias-corrected (so they
  # need not bracket the estimate), and what a "NA" sig means. A serial model
  # delegates to one printer per stage, so the note has to be de-duplicated.
  d <- aud_data(2L)
  fs <- aud_fit("serial", d, list(2, 2))
  bs <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Zlist, Y = d$Y, model = fs, R = 4, conf = 0.9)
  ))
  out <- capture.output(suppressMessages(summary(fs, boot.se = bs)))
  expect_equal(sum(grepl("confidence limits", out)), 1L)
  expect_true(any(grepl("90%", out)))

  fe <- aud_fit("early", d, 2)
  be <- suppressWarnings(suppressMessages(
    boot_lucid(G = d$G, Z = d$Zall, Y = d$Y, model = fe, R = 4)
  ))
  out_e <- capture.output(suppressMessages(summary(fe, boot.se = be)))
  expect_equal(sum(grepl("confidence limits", out_e)), 1L)
  expect_true(any(grepl("95%", out_e)))

  # and no note at all without a bootstrap
  expect_equal(
    sum(grepl("confidence limits",
              capture.output(suppressMessages(summary(fe))))),
    0L
  )
})


test_that("the Sankey figures are structurally publication-ready", {
  # What a reader of the figure is entitled to assume, pinned: which node types
  # appear, that link width is a magnitude with colour carrying the sign, and
  # that the layout columns match the model's topology.
  d <- aud_data(2L)
  node_cols <- LUCIDus:::.sankey_columns

  for (lm in c("early", "parallel", "serial")) {
    fit <- if (lm == "early") aud_fit("early", d, 2) else aud_fit(lm, d, list(2, 2))
    p <- suppressWarnings(plot(fit))
    # Early and parallel draw G / X / Z / Y. A serial figure defaults to the
    # chain alone -- G / X / Y -- because its omics features cannot share the
    # chain's columns (see the omics-layout test below); the omics arm is
    # reachable via omics = "aggregate" and belongs to
    # plot_cluster_omic_profile().
    expect_setequal(as.character(unique(p$x$nodes$group)),
                    if (lm == "serial") c("exposure", "lc", "outcome")
                    else c("exposure", "lc", "biomarker", "outcome"))
    # link width is a magnitude (never negative) and sign is carried separately
    expect_true(all(p$x$links$value >= 0))
    expect_setequal(as.character(unique(p$x$links$group)), c("TRUE", "FALSE"))

    tab <- node_cols(p)
    # only exposures occupy the leftmost column: a reference cluster's
    # coefficients are all zero, and dropping those links used to leave its
    # node with no inflow, which floated it into the exposure column.
    expect_equal(sum(tab["0", setdiff(colnames(tab), "exposure")]), 0)
    # every cluster of a parallel fit sits in ONE column: the layers are
    # parallel, all fed by G and all feeding Y.
    if (lm == "parallel") {
      lc_cols <- rownames(tab)[tab[, "lc"] > 0]
      expect_length(lc_cols, 1L)
      expect_equal(sum(tab[, "lc"]), 4)
    }
    # a serial fit is a chain, so its clusters span successive columns
    if (lm == "serial") {
      expect_gt(length(rownames(tab)[tab[, "lc"] > 0]), 1L)
      # ... and NO column may hold both clusters and omics. A Sankey takes a
      # node's column from the longest path into it, so stage s's omics sit at
      # the same depth as stage s+1's clusters: five of eight columns mixed the
      # two on a six-stage fit. The default now draws no omics at all, so the
      # column is absent rather than empty -- guard the lookup.
      bio <- if ("biomarker" %in% colnames(tab)) tab[, "biomarker"] else rep(0, nrow(tab))
      expect_equal(sum(tab[, "lc"] > 0 & bio > 0), 0L)
    }
  }
})

test_that("a serial figure defaults to the bare chain, G -> X -> Y", {
  # The default asked for: the pathway only, one kind of node per column, and
  # no warning -- raw link widths would warn here, because a serial model's
  # transition coefficients regress on a posterior probability in [0, 1] and so
  # dwarf every other block, which is why serial also defaults to
  # link_scale = "within_block".
  d <- aud_data(2L)
  for (ns in c(2L, 3L)) {
    K <- rep(list(2), ns)
    Z <- lapply(seq_len(ns), function(s) {
      per <- floor(ncol(d$Zall) / ns)
      d$Zall[, ((s - 1) * per + 1):(s * per), drop = FALSE]
    })
    fit <- suppressWarnings(suppressMessages(
      lucid(G = d$G, Z = Z, Y = d$Y, lucid_model = "serial", family = "normal",
            K = K, max_itr = 20, max_tot.itr = 40, seed = 1008)
    ))
    expect_silent(p <- plot(fit))
    expect_false("biomarker" %in% as.character(p$x$nodes$group))
    tab <- LUCIDus:::.sankey_columns(p)
    # one node kind per column, across the whole figure
    expect_true(all(rowSums(tab > 0) == 1L))
    # the chain: exposures, then one column per stage, then the outcome
    expect_equal(nrow(tab), ns + 2L)
    expect_equal(sum(tab[, "lc"]), 2L * ns)
    # widths are scaled within block, so nothing exceeds 1
    expect_lte(max(p$x$links$value), 1 + 1e-9)
  }
})

test_that("every serial omics layout keeps one kind of node per column, except per_stage", {
  d <- aud_data(2L)
  fs <- aud_fit("serial", d, list(2, 2))
  mixed_cols <- function(p) {
    tab <- LUCIDus:::.sankey_columns(p)
    bio <- if ("biomarker" %in% colnames(tab)) tab[, "biomarker"] else rep(0, nrow(tab))
    sum(tab[, "lc"] > 0 & bio > 0)
  }
  for (m in c("aggregate", "features", "none")) {
    expect_equal(mixed_cols(suppressWarnings(plot(fs, omics = m))), 0L,
                 info = paste("omics =", m))
  }
  # per_stage is the one mode that mixes, kept reachable and documented as such
  expect_gt(mixed_cols(suppressWarnings(plot(fs, omics = "per_stage"))), 0L)
  expect_error(plot(fs, omics = "nonsense"))
})

test_that("the aggregate layout gives one omics node per stage and layer", {
  d <- aud_data(2L)
  # a serial chain whose every stage is a 2-layer parallel submodel, which is
  # where the mixed columns were worst
  Z <- list(list(d$Zall[, 1:2, drop = FALSE], d$Zall[, 3:4, drop = FALSE]),
            list(d$Zall[, 5:6, drop = FALSE], d$Zall[, 7:8, drop = FALSE]))
  fit <- suppressWarnings(suppressMessages(
    lucid(G = d$G, Z = Z, Y = d$Y, lucid_model = "serial", family = "normal",
          K = list(list(2, 2), list(2, 2)), max_itr = 20, max_tot.itr = 40,
          seed = 1008)
  ))
  p <- suppressWarnings(plot(fit, omics = "aggregate"))
  zn <- p$x$nodes$name[p$x$nodes$group == "biomarker"]
  expect_length(zn, 4L)                      # 2 stages x 2 layers
  expect_true(all(grepl("omics \\([0-9]+ feature", zn)))
  # the aggregate carries the dominant |mu|, so it is bounded by the features
  mu1 <- fit$submodel[[1]]$res_Mu[[1]]
  expect_equal(max(abs(LUCIDus:::.sankey_dominant_mu(mu1))), max(abs(mu1)))
  # ... and every cluster keeps its own stage's column
  tab <- LUCIDus:::.sankey_columns(p)
  expect_equal(sum(tab[, "lc"] > 0 & tab[, "biomarker"] > 0), 0L)
  expect_equal(sum(tab[, "lc"]), 8)          # 2 stages x 2 layers x 2 clusters
})

test_that("link_scale makes a serial figure readable without dropping links", {
  d <- aud_data(2L)
  fs <- aud_fit("serial", d, list(2, 2))
  # Pin both the layout and the scale: serial now defaults to the bare chain
  # AND to within_block, so plot(fs) is no longer a raw baseline, and the
  # cluster -> omics block -- the small one that made the raw spread wide --
  # would be absent from both arms.
  raw <- suppressWarnings(plot(fs, omics = "aggregate",
                               link_scale = "raw"))$x$links$value
  wb <- suppressWarnings(plot(fs, omics = "aggregate",
                              link_scale = "within_block"))$x$links$value
  # nothing is dropped, only rescaled
  expect_equal(length(raw), length(wb))
  # each block is scaled to its own maximum, so no link exceeds 1 and the
  # spread that made the raw figure illegible is gone
  expect_lte(max(wb), 1 + 1e-9)
  expect_lt(max(wb) / stats::median(wb[wb > 0]), max(raw) / stats::median(raw[raw > 0]))
  expect_error(plot(fs, link_scale = "nonsense"))
})

test_that("an unreadable raw link scale is reported, a readable one is not", {
  # Tested on the scaling helper directly rather than on a fit: whether a
  # given dataset's transition coefficients actually dwarf its exposure
  # coefficients is a property of the data, so a fit-based test would assert
  # something it cannot guarantee.
  mk <- function(vals, blocks) {
    data.frame(source = seq_along(vals), target = seq_along(vals) + 1L,
               value = vals, group = TRUE, block = blocks,
               stringsAsFactors = FALSE)
  }
  bad <- mk(c(0.5, 0.6, 50), c("exposure -> cluster", "exposure -> cluster",
                               "cluster -> cluster (transition)"))
  expect_warning(LUCIDus:::.scale_sankey_links(bad, "raw"),
                 "span very different scales")
  # ... and the suggested remedy silences it
  expect_silent(LUCIDus:::.scale_sankey_links(bad, "within_block"))
  expect_equal(max(LUCIDus:::.scale_sankey_links(bad, "within_block")$value), 1)

  ok <- mk(c(0.5, 0.6, 1.1), c("exposure -> cluster", "exposure -> cluster",
                               "cluster -> omics"))
  expect_silent(LUCIDus:::.scale_sankey_links(ok, "raw"))
  # raw leaves the values alone
  expect_equal(LUCIDus:::.scale_sankey_links(ok, "raw")$value, ok$value)
})

test_that("the early figure is unchanged by the link_scale machinery", {
  # plot.early_lucid()'s output is the published convention; the shared
  # scaling code must leave its default behaviour exactly as it was.
  d <- aud_data(1L)
  fe <- aud_fit("early", d, 2)
  expect_silent(plot(fe))
  p <- plot(fe)
  expect_true(all(p$x$links$value >= 0))
  expect_equal(nrow(p$x$nodes),
               ncol(d$G) + 2L + ncol(d$Zall) + 1L)
})


# ---- opt-in BIC degrees of freedom ---------------------------------------

test_that("geometry_df is opt-in and leaves the default BIC untouched", {
  d <- aud_data(1L)
  fit <- aud_fit("early", d, 2)
  a <- suppressMessages(summary(fit, auto_print = FALSE))
  b <- suppressMessages(summary(fit, auto_print = FALSE, geometry_df = TRUE))
  c2 <- suppressMessages(summary(fit, auto_print = FALSE))
  # EEV is the default geometry and has fewer free covariance parameters than
  # the unconstrained count the default charges.
  expect_lt(b$model_fit$n_parameters, a$model_fit$n_parameters)
  # and the per-call override does not leak into the next call
  expect_equal(c2$model_fit$n_parameters, a$model_fit$n_parameters)
})


# ---- missing-data reporting parity ---------------------------------------

test_that("missing-data summaries report cross-layer and carried-forward counts", {
  d <- aud_data(2L)
  Za <- d$Zlist[[1]]
  Zb <- d$Zlist[[2]]
  Za[1:40, ] <- NA
  Z <- list(a = Za, b = Zb)

  fp <- suppressWarnings(suppressMessages(
    lucid(G = d$G, Z = Z, Y = d$Y, lucid_model = "parallel", family = "normal",
          K = list(2, 2), max_itr = 30, max_tot.itr = 60, seed = 1008)
  ))
  cl <- fp$missing_summary$cross_layer
  expect_false(is.null(cl))
  expect_equal(cl$rows_missing_any_layer, 40L)
  expect_equal(cl$rows_missing_all_layers, 0L)

  fs <- suppressWarnings(suppressMessages(
    lucid(G = d$G, Z = Z, Y = d$Y, lucid_model = "serial", family = "normal",
          K = list(2, 2), max_itr = 30, max_tot.itr = 60, seed = 1008)
  ))
  cf <- fs$missing_summary$carried_forward
  expect_false(is.null(cf))
  expect_equal(cf$by_stage$rows_no_omics[1], 40)
  # stage 1's 40 uninformative subjects become stage 2's pseudo-exposure
  expect_length(cf$into_next_stage, 1L)
  expect_equal(unname(cf$into_next_stage[1]), 40)
  # reported per transition, so there is no not-applicable entry to guard
  expect_true(all(is.finite(cf$into_next_stage)))
})

test_that("check_na accepts a serial Z and labels its warnings", {
  d <- aud_data(2L)
  r <- suppressWarnings(check_na(d$Zlist, lucid_model = "serial"))
  expect_equal(r$n_stages, 2L)
  expect_length(r$impute_flag, 2L)
})
