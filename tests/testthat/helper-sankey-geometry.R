# Rendered-geometry harness for the Sankey figures.
#
# Every other layout test in this suite goes through LUCIDus:::.sankey_columns(),
# an R port of networkD3's computeNodeBreadths()/moveSinksRight().  The port is
# what made the 3.3.0 serial-column fix possible, but nothing ever checked it
# against the JavaScript the widget actually ships -- so a port that drifted
# from the real layout would take every one of those tests with it.
#
# networkD3 0.4.1 bundles its own pre-nodeAlign d3.sankey fork plus d3 4.9.1.
# V8 runs both headlessly, so the real layout engine can be exercised without a
# browser: no Chrome, no screenshots, no htmlwidgets plumbing.  What this does
# NOT cover is SVG rendering -- fonts, labels, colours, the actual <path>
# geometry.  It covers the layout engine, which is where the defects were.

# TRUE when the harness can run at all.
sankey_geom_available <- function() {
  requireNamespace("V8", quietly = TRUE) &&
    nzchar(system.file("htmlwidgets/lib/sankey.js", package = "networkD3"))
}

# A V8 context with d3 and the bundled sankey fork loaded.  Built once per test
# file; d3 v4 touches `document`/`window` at load time, so those are stubbed.
sankey_geom_ctx <- local({
  ctx <- NULL
  function() {
    if (!is.null(ctx)) return(ctx)
    N <- system.file(package = "networkD3")
    ctx <<- V8::v8()
    ctx$eval(paste(
      "var window = this;",
      "var document = { documentElement: {},",
      "  createElement: function(){ return { style: {} }; },",
      "  createElementNS: function(){ return { style: {} }; } };"))
    ctx$source(file.path(N, "htmlwidgets/lib/d3-4.9.1/d3.min.js"))
    ctx$source(file.path(N, "htmlwidgets/lib/sankey.js"))
    ctx
  }
})

# Run the widget's own layout and return the geometry it produces.
#
# The layout options are read OFF THE WIDGET rather than hard-coded: passing a
# different sinksRight/nodeWidth/nodePadding than the user's figure uses would
# validate a layout nobody sees.  `width`/`height` are the one exception -- a
# sankeyNetwork() sizes itself to its container, so absolute coordinates are
# canvas-dependent; column STRUCTURE and RELATIVE widths are not, and those are
# all these tests assert.
#
# @return list(nodes, links): nodes gain x/y/dy, links gain dy/sy/ty.
sankey_geometry <- function(p, width = 900, height = 500) {
  ctx <- sankey_geom_ctx()
  o <- p$x$options
  ctx$assign("nodes", data.frame(name = as.character(p$x$nodes$name),
                                 stringsAsFactors = FALSE))
  ctx$assign("links", data.frame(source = as.integer(p$x$links$source),
                                 target = as.integer(p$x$links$target),
                                 value = as.numeric(p$x$links$value)))
  ctx$assign("opts", list(
    nodeWidth = if (is.null(o$nodeWidth)) 15 else as.numeric(o$nodeWidth),
    nodePadding = if (is.null(o$nodePadding)) 10 else as.numeric(o$nodePadding),
    sinksRight = isTRUE(o$sinksRight),
    iterations = if (is.null(o$iterations)) 32 else as.numeric(o$iterations),
    width = width, height = height))
  # Tag the indices BEFORE the layout: computeNodeLinks() swaps link.source /
  # link.target for the node objects themselves, and each node holds
  # sourceLinks/targetLinks pointing back, so serializing a link afterwards
  # walks a cycle. Only scalars are read back out.
  ctx$eval("
    nodes.forEach(function(d, i) { d._i = i; });
    var sk = d3.sankey()
      .nodeWidth(opts.nodeWidth)
      .nodePadding(opts.nodePadding)
      .size([opts.width, opts.height]);
    if (typeof sk.sinksRight === 'function') sk.sinksRight(opts.sinksRight);
    sk.nodes(nodes).links(links).layout(opts.iterations);
    var geom = {
      nodes: nodes.map(function(d, i) {
        return { i: i, name: d.name, x: d.x, y: d.y, dy: d.dy };
      }),
      links: links.map(function(d) {
        return { source: (d.source && d.source._i !== undefined) ? d.source._i : d.source,
                 target: (d.target && d.target._i !== undefined) ? d.target._i : d.target,
                 value: d.value, dy: d.dy, sy: d.sy, ty: d.ty };
      })
    };
  ")
  g <- jsonlite::fromJSON(ctx$get("JSON.stringify(geom)"))
  # d3 replaces link.source/target with node OBJECTS during layout, so recover
  # the indices from the widget instead of trusting the round-trip
  g$links$source <- as.integer(p$x$links$source)
  g$links$target <- as.integer(p$x$links$target)
  g
}

# Integer column index per node, from the rendered x coordinates.
#
# computeNodeBreadths() assigns integer columns and then scales them by a
# constant (scaleNodeBreadths), so distinct x values rank in column order.
# Ranking rather than dividing keeps this correct when a column ends up empty.
sankey_rendered_columns <- function(g) {
  xs <- sort(unique(round(g$nodes$x, 6)))
  match(round(g$nodes$x, 6), xs) - 1L
}

# The same column x node-group table that LUCIDus:::.sankey_columns() predicts,
# built from rendered coordinates instead. Row labels are dropped on both sides
# before comparison: the port labels columns by their pre-scaling index and
# tables only the occupied ones, so the comparable content is the per-column
# composition, not the labels.
sankey_rendered_table <- function(p, g) {
  table(column = sankey_rendered_columns(g), type = p$x$nodes$group)
}
