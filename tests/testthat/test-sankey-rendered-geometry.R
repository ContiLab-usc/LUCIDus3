# The Sankey figures, checked against the layout engine the widget actually
# ships rather than against LUCIDus's R port of it.  See
# helper-sankey-geometry.R for what this does and does not cover.
skip_on_cran()
skip_if_not_installed("V8")
skip_if_not_installed("jsonlite")
skip_if_not(sankey_geom_available(), "networkD3's bundled sankey.js not found")

geo_inputs <- function(n = 300) {
  list(G = sim_data$G[seq_len(n), , drop = FALSE],
       Z = sim_data$Z[seq_len(n), , drop = FALSE],
       Y = sim_data$Y_normal[seq_len(n), , drop = FALSE])
}

# One fit per strategy, plus serial chains of several lengths: the column
# collision fixed in 3.3.0 only appeared from stage 2 on, and got worse with
# depth.
geo_fits <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    d <- geo_inputs()
    Zs <- function(s) {
      w <- split(seq_len(ncol(d$Z)), cut(seq_len(ncol(d$Z)), s, labels = FALSE))
      lapply(w, function(j) d$Z[, j, drop = FALSE])
    }
    q <- function(...) suppressWarnings(suppressMessages(
      lucid(G = d$G, Y = d$Y, seed = 1, max_itr = 20, max_tot.itr = 40, ...)))
    cache <<- list(
      early = q(Z = d$Z, lucid_model = "early", family = "normal", K = 2),
      parallel = q(Z = Zs(2), lucid_model = "parallel", family = "normal",
                   K = list(2, 2)),
      serial2 = q(Z = Zs(2), lucid_model = "serial", family = "normal",
                  K = list(2, 2)),
      serial3 = q(Z = Zs(3), lucid_model = "serial", family = "normal",
                  K = list(2, 2, 2)),
      serial4 = q(Z = Zs(4), lucid_model = "serial", family = "normal",
                  K = list(2, 2, 2, 2))
    )
    cache
  }
})

test_that("the R port of the layout agrees with the shipped JavaScript", {
  # This is the assertion the other layout tests rest on: four tests in
  # test-audit-2026b-provenance-and-parity.R read .sankey_columns(), and if the
  # port drifted from d3.sankey they would all drift with it, silently.
  for (nm in names(geo_fits())) {
    p <- plot(geo_fits()[[nm]])
    g <- sankey_geometry(p)
    port <- LUCIDus:::.sankey_columns(p)
    rendered <- sankey_rendered_table(p, g)
    expect_equal(nrow(rendered), nrow(port), info = nm)       # same column count
    expect_equal(unname(as.matrix(rendered)), unname(as.matrix(port)),
                 info = nm)                                    # same composition
  }
})

test_that("no rendered column mixes clusters with omics features", {
  # The 3.3.0 defect: stage-s omics shared a column with stage-(s+1) clusters.
  # Checked here in rendered coordinates, not predicted ones.
  #
  # Note this is NOT "one node kind per column": the early figure puts the
  # outcome in the same column as the biomarkers, because both sit at depth 2,
  # and that is the published R Journal layout. The contract is specifically
  # that CLUSTERS are never mixed with omics features.
  for (nm in names(geo_fits())) {
    p <- plot(geo_fits()[[nm]])
    g <- sankey_geometry(p)
    tab <- sankey_rendered_table(p, g)
    if (!all(c("lc", "biomarker") %in% colnames(tab))) next
    mixed <- sum(tab[, "lc"] > 0 & tab[, "biomarker"] > 0)
    expect_equal(mixed, 0L, info = nm)
  }
})

test_that("every rendered node has a finite position", {
  # d3.sankey places a node at the VALUE-WEIGHTED mean of its neighbours and
  # does not guard a zero denominator, so a node whose entire inflow is zero --
  # which is exactly a reference cluster, whose assignment coefficients are the
  # reference level -- lands at NaN, and the NaN then propagates to whatever
  # averages over it. See .floor_sankey_zero_widths().
  for (nm in names(geo_fits())) {
    for (om in c("none", "aggregate")) {
      p <- suppressWarnings(plot(geo_fits()[[nm]], omics = om))
      g <- sankey_geometry(p)
      info <- paste(nm, om)
      expect_false(anyNA(g$nodes$x), info = info)
      expect_false(anyNA(g$nodes$y), info = info)
      expect_false(anyNA(g$nodes$dy), info = info)
      expect_false(anyNA(g$links$dy), info = info)
      expect_true(all(is.finite(g$nodes$y)), info = info)
    }
  }
})

test_that("a serial figure's omics modes land where the layout analysis says", {
  f <- geo_fits()$serial3
  # aggregate: one omics node per stage, pushed right, still unmixed
  p_agg <- suppressWarnings(plot(f, omics = "aggregate"))
  g_agg <- sankey_geometry(p_agg)
  tab_agg <- sankey_rendered_table(p_agg, g_agg)
  expect_equal(sum(tab_agg[, "lc"] > 0 & tab_agg[, "biomarker"] > 0), 0L)
  expect_true("biomarker" %in% colnames(tab_agg))
  # the chain default draws no omics node at all
  tab_def <- sankey_rendered_table(plot(f), sankey_geometry(plot(f)))
  expect_false("biomarker" %in% colnames(tab_def))
  expect_lt(sum(tab_def), sum(tab_agg))
  # per_stage is the one mode that still mixes, and is documented as such
  p_ps <- suppressWarnings(plot(f, omics = "per_stage"))
  tab_ps <- sankey_rendered_table(p_ps, sankey_geometry(p_ps))
  expect_gt(sum(tab_ps[, "lc"] > 0 & tab_ps[, "biomarker"] > 0), 0L)
})

test_that("rendered link width is proportional to the effect size it encodes", {
  # links carry value = abs(effect), so a rendered dy must be the value times
  # one shared scale factor -- that is what "the link represents effect size"
  # has to mean for the figure to be readable
  for (nm in c("early", "parallel", "serial3")) {
    p <- plot(geo_fits()[[nm]])
    g <- sankey_geometry(p)
    v <- g$links$value
    dy <- g$links$dy
    keep <- v > 0
    skip_if_not(sum(keep) > 1, "not enough non-zero links")
    ratio <- dy[keep] / v[keep]
    expect_lt(stats::sd(ratio) / mean(ratio), 1e-6, label = paste(nm, "width/value"))
    # a zero-magnitude effect is floored to keep the layout finite, so it must
    # still render sub-pixel rather than as a visible link
    expect_lt(min(dy), 1e-5, label = paste(nm, "floored width"))
  }
})

test_that("the serial within_block default compresses the width spread that raw leaves", {
  f <- geo_fits()$serial3
  spread <- function(p) {
    g <- sankey_geometry(p)
    w <- g$links$dy[g$links$dy > 0]
    max(w) / stats::median(w)
  }
  # the raw arm warns about exactly the disparity being measured
  raw <- suppressWarnings(spread(plot(f, omics = "aggregate", link_scale = "raw")))
  wb <- spread(suppressWarnings(plot(f, omics = "aggregate",
                                     link_scale = "within_block")))
  # a serial model's transition coefficients regress on a probability confined
  # to [0,1], so on a shared scale they dwarf every exposure effect
  expect_gt(raw, 5)
  expect_lt(wb, raw)
})

test_that("nodes do not overlap and stay on the canvas", {
  # resolveCollisions() is what guarantees this and nothing had exercised it
  W <- 900; H <- 500
  for (nm in names(geo_fits())) {
    p <- plot(geo_fits()[[nm]])
    g <- sankey_geometry(p, width = W, height = H)
    pad <- if (is.null(p$x$options$nodePadding)) 10 else p$x$options$nodePadding
    nd <- g$nodes
    expect_true(all(nd$y >= -1e-6), info = nm)
    expect_true(all(nd$y + nd$dy <= H + 1e-6), info = nm)
    expect_true(all(nd$x >= -1e-6 & nd$x <= W + 1e-6), info = nm)
    for (col in unique(round(nd$x, 6))) {
      inc <- nd[round(nd$x, 6) == col, , drop = FALSE]
      inc <- inc[order(inc$y), , drop = FALSE]
      if (nrow(inc) < 2) next
      gaps <- inc$y[-1] - (inc$y[-nrow(inc)] + inc$dy[-nrow(inc)])
      # padding may be squeezed when a column is full, but nodes must not overlap
      expect_true(all(gaps > -1e-6), info = paste(nm, "column", col))
    }
  }
})

test_that("a reference cluster stays in its own stage's column", {
  # 3.3.0 adds zero-width transition links for reference clusters precisely so
  # moveSinksRight()'s "all my targets are sinks" rule cannot drag them out of
  # their stage.  Without them all 14 reference clusters of the 6-stage figure
  # collapsed into one column.
  f <- geo_fits()$serial4
  p <- suppressWarnings(plot(f, omics = "aggregate"))  # sinksRight TRUE here
  expect_true(isTRUE(p$x$options$sinksRight))
  g <- sankey_geometry(p)
  cols <- sankey_rendered_columns(g)
  lc <- which(p$x$nodes$group == "lc")
  skip_if_not(length(lc) > 2, "no cluster nodes to compare")
  # cluster nodes must occupy several distinct columns, one per stage -- not be
  # piled into a single one
  expect_gt(length(unique(cols[lc])), 1L)
  # and every column that holds clusters holds only clusters
  tab <- sankey_rendered_table(p, g)
  for (cc in unique(cols[lc])) {
    row <- tab[as.character(cc), ]
    expect_equal(sum(row[names(row) != "lc"]), 0L,
                 info = paste("column", cc))
  }
})
