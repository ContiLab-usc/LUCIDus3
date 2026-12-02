#' \code{NULL}-coalescing operator
#'
#' @param a A value, possibly \code{NULL}.
#' @param b Fallback used when \code{a} is \code{NULL}.
#' @return \code{a} if it is not \code{NULL}, otherwise \code{b}.
#' @noRd
`%||%` <- function(a, b) {
  if (!is.null(a)) a else b
}

#' Visualize an early-integration LUCID model through a Sankey diagram
#' @description
#' Draws the fitted model as a Sankey diagram: exposures flow into the latent
#' clusters, and the clusters flow on into the omics features and the outcome.
#' Each node is either a variable (exposure, omics or outcome) or a latent
#' cluster, and its colour indicates which. Each link is an estimated
#' association: its width is the magnitude of the effect and its colour the
#' sign, so the diagram shows at a glance which exposures drive which cluster
#' and how that cluster differs in the omics layer.
#'
#' Only exposures and omics features retained by the model are drawn, so a
#' penalized fit yields a correspondingly sparser diagram.
#'
#' @section Model types:
#' All three integration strategies have a Sankey method:
#' \code{\link{plot.lucid_parallel}} draws one cluster set per omics layer,
#' and \code{\link{plot.lucid_serial}} draws the chain of stages with their
#' transition coefficients. They share this method's visual language and
#' appearance options.
#'
#' @param x A LUCID model fitted by \code{\link{estimate_lucid}} or
#'   \code{\link{lucid}}, of class \code{early_lucid}.
#' @param ... Appearance options, all optional:
#'   \describe{
#'     \item{G_color}{Colour of the exposure nodes (default \code{"dimgray"}).}
#'     \item{X_color}{Colour of the latent-cluster nodes (default
#'       \code{"#eb8c30"}).}
#'     \item{Z_color}{Colour of the omics nodes (default \code{"#2fa4da"}).}
#'     \item{Y_color}{Colour of the outcome node (default \code{"#afa58e"}).}
#'     \item{pos_link_color}{Colour of links with a positive effect (default
#'       \code{"#67928b"}).}
#'     \item{neg_link_color}{Colour of links with a negative effect (default
#'       \code{"#d1e5eb"}).}
#'     \item{fontsize}{Node label size in points (default \code{7}).}
#'     \item{link_scale}{How link width encodes effect size.
#'       \code{"raw"} (the default, and this method's long-standing
#'       behaviour) makes width proportional to \eqn{|effect|} across the
#'       whole figure. A Sankey has only one width scale, though, and LUCID's
#'       coefficient blocks are not on comparable scales -- exposure-to-cluster
#'       links are multinomial log-odds, cluster-to-omics links are cluster
#'       means, and a serial model's cluster-to-cluster transitions are
#'       regressions on a posterior probability confined to \eqn{[0,1]} and so
#'       can be tens of times larger than anything else. When one block's
#'       magnitudes dwarf another's by more than 20-fold the default warns,
#'       because the smaller block draws as hairlines.
#'       \code{"within_block"} divides each block by its own maximum, so
#'       widths are comparable \emph{within} a block -- which exposure drives
#'       cluster assignment most, which feature separates the clusters most --
#'       but not across blocks. Use it for a figure that has to be read.}
#'     \item{omics}{\strong{Serial models only} (ignored here and by
#'       \code{\link{plot.lucid_parallel}}, whose columns do not collide):
#'       how to draw the omics features, one of \code{"none"} (the default --
#'       the bare chain), \code{"aggregate"}, \code{"features"} or
#'       \code{"per_stage"}. See \code{\link{plot.lucid_serial}}.}
#'   }
#'
#' @return An HTML widget created by \code{\link[networkD3]{sankeyNetwork}}. It
#'   renders when printed, in the RStudio viewer or a browser, and can be written
#'   to a standalone file with \code{htmlwidgets::saveWidget}.
#'
#' @import networkD3
#' @importFrom jsonlite toJSON
#'
#' @export
#'
#' @examples
#' # prepare data (a small subset keeps the example quick)
#' G <- sim_data$G[1:150, ]
#' Z <- sim_data$Z[1:150, ]
#' Y_normal <- sim_data$Y_normal[1:150, , drop = FALSE]
#'
#' # plot lucid model
#' fit1 <- estimate_lucid(G = G, Z = Z, Y = Y_normal, lucid_model = "early",
#' CoY = NULL, family = "normal", K = 2, seed = 1008,
#' max_itr = 20, max_tot.itr = 50)
#' plot(fit1)
#'
#' # change node color
#' plot(fit1, G_color = "yellow")
#' plot(fit1, Z_color = "red")
#'
#' # change link color
#' plot(fit1, pos_link_color = "red", neg_link_color = "green")
plot.early_lucid <- function(x, ...) {
  if (!inherits(x, "early_lucid")) {
    stop("`x` must be a fitted early_lucid model (from lucid() or estimate_lucid() ",
        "with lucid_model = 'early').")
  }
  args <- list(...)
  G_color <- args$G_color %||% "dimgray"
  X_color <- args$X_color %||% "#eb8c30"
  Z_color <- args$Z_color %||% "#2fa4da"
  Y_color <- args$Y_color %||% "#afa58e"
  pos_link_color <- args$pos_link_color %||% "#67928b"
  neg_link_color <- args$neg_link_color %||% "#d1e5eb"
  fontsize <- args$fontsize %||% 7
  
  K <- x$K
  var.names <- x$var.names
  pars <- x$pars
  dimG <- length(var.names$Gnames)
  dimZ <- length(var.names$Znames)
  valueGtoX <- as.vector(t(x$res_Beta[, -1]))
  valueXtoZ <- as.vector(t(x$res_Mu))
  valueXtoY <- as.vector(x$res_Gamma$beta)[1:K]
  valueXtoY[1] <- 0
  GtoX <- data.frame(source = rep(x$var.names$Gnames, K),
                     target = paste0("Latent Cluster", as.vector(sapply(1:K, function(x) rep(x, dimG)))),
                     value = abs(valueGtoX),
                     group = as.factor(valueGtoX > 0))
  XtoZ <- data.frame(source = paste0("Latent Cluster", as.vector(sapply(1:K, function(x) rep(x, dimZ)))),
                     target = rep(var.names$Znames, K),
                     value = abs(valueXtoZ),
                     group = as.factor(valueXtoZ > 0))
  XtoY <- data.frame(source = paste0("Latent Cluster", 1:K),
                     target = rep(var.names$Ynames, K),
                     value = abs(valueXtoY),
                     group = as.factor(valueXtoY > 0))
  # Tag the blocks and apply `link_scale` the same way the parallel and serial
  # methods do, so all three share one convention. The default ("raw") leaves
  # these values untouched, so this method's published output is unchanged.
  GtoX$block <- "exposure -> cluster"
  XtoZ$block <- "cluster -> omics"
  XtoY$block <- "cluster -> outcome"
  links <- rbind(GtoX, XtoZ, XtoY)
  links <- .scale_sankey_links(links, .sankey_opts(args)$link_scale)
  links <- .floor_sankey_zero_widths(links)
  nodes <- data.frame(name = unique(c(as.character(links$source), as.character(links$target))),
                      group = as.factor(c(rep("exposure", dimG),
                                          rep("lc", K),
                                          rep("biomarker", dimZ), "outcome")))
  links$IDsource <- match(links$source, nodes$name) - 1
  links$IDtarget <- match(links$target, nodes$name) - 1
  color_scale <- data.frame(domain = c("exposure", "lc", "biomarker", "outcome", "TRUE", "FALSE"),
                            range = c(G_color, X_color, Z_color, Y_color, pos_link_color, neg_link_color))
  
  p <- sankeyNetwork(Links = links,
                     Nodes = nodes,
                     Source = "IDsource",
                     Target = "IDtarget",
                     Value = "value",
                     NodeID = "name",
                     colourScale = JS(
                       sprintf(
                         'd3.scaleOrdinal()
                               .domain(%s)
                               .range(%s)',
                         jsonlite::toJSON(color_scale$domain),
                         jsonlite::toJSON(color_scale$range)
                       )),
                     LinkGroup = "group",
                     NodeGroup = "group",
                     sinksRight = FALSE,
                     fontSize = fontsize)
  p
}

#' Default appearance options for every LUCID Sankey diagram
#'
#' Shared by \code{\link{plot.early_lucid}},
#' \code{\link{plot.lucid_parallel}} and \code{\link{plot.lucid_serial}} so
#' the three diagrams cannot drift apart.
#'
#' @param args The \code{list(...)} captured at the call site.
#' @return A named list of appearance settings.
#' @noRd
.sankey_opts <- function(args) {
  list(
    G_color = args$G_color %||% "dimgray",
    X_color = args$X_color %||% "#eb8c30",
    Z_color = args$Z_color %||% "#2fa4da",
    Y_color = args$Y_color %||% "#afa58e",
    pos_link_color = args$pos_link_color %||% "#67928b",
    neg_link_color = args$neg_link_color %||% "#d1e5eb",
    fontsize = args$fontsize %||% 7,
    link_scale = match.arg(args$link_scale %||% "raw",
                           c("raw", "within_block")),
    # Serial only; see plot.lucid_serial(). Validated here so a typo errors
    # wherever it is passed.
    omics = match.arg(args$omics %||% "none",
                      c("none", "aggregate", "features", "per_stage")),
    # Which of networkD3's two topological alignment modes to use. Early and
    # parallel keep FALSE (their layouts are already one-kind-per-column, and
    # parallel is provably identical under either setting); a serial fit sets
    # TRUE for the modes that need every omics leaf pushed out of the chain's
    # columns.
    sinks_right = FALSE
  )
}


#' One block of Sankey links from a coefficient matrix
#'
#' Every LUCID diagram is built from the same shape: a coefficient matrix whose
#' rows are target nodes (latent clusters, or the outcome) and whose columns are
#' source nodes (exposures, upstream clusters, or omics features). Link width is
#' the magnitude of the coefficient and link colour its sign, as in
#' \code{\link{plot.early_lucid}}.
#'
#' @param coefs A matrix: one row per target, one column per source.
#' @param source_names,target_names Node labels.
#' @param flip If \code{TRUE}, the matrix rows are SOURCES and its columns
#'   targets (used for the cluster-to-omics block, where rows are clusters).
#' @return A data frame of links. Zero-magnitude links are KEPT (they draw as
#'   nothing): a reference cluster's coefficients are all zero by construction,
#'   so dropping them left that node with no inflow, and the Sankey layout --
#'   which assigns a column from the longest path into a node -- then placed it
#'   in the leftmost column among the exposures instead of alongside its own
#'   cluster set. \code{\link{plot.early_lucid}} has always kept them.
#' @noRd
.sankey_block <- function(coefs, source_names, target_names, flip = FALSE,
                         block = NA_character_) {
  coefs <- as.matrix(coefs)
  if (!length(coefs) || !nrow(coefs) || !ncol(coefs)) return(NULL)
  if (flip) {
    # rows = sources (clusters), columns = targets (features)
    src <- rep(source_names, times = ncol(coefs))
    tgt <- rep(target_names, each = nrow(coefs))
    val <- as.vector(coefs)
  } else {
    # rows = targets (clusters), columns = sources (predictors)
    src <- rep(source_names, each = nrow(coefs))
    tgt <- rep(target_names, times = ncol(coefs))
    val <- as.vector(coefs)
  }
  keep <- is.finite(val)
  if (!any(keep)) return(NULL)
  data.frame(source = as.character(src)[keep],
             target = as.character(tgt)[keep],
             value = abs(val[keep]),
             group = as.factor(val[keep] > 0),
             block = block,
             stringsAsFactors = FALSE)
}


#' Keep zero-magnitude links renderable
#'
#' A reference cluster's inflow is zero by construction (its assignment
#' coefficients are the reference level, so every \eqn{G \to X} link into it is
#' exactly 0), and LUCIDus keeps those links rather than dropping them so the
#' node stays in its own column. But \code{d3.sankey} positions a node by the
#' VALUE-WEIGHTED mean of its neighbours
#' (\code{d3.sum(targetLinks, weightedSource) / d3.sum(targetLinks, value)}) with
#' no guard on a zero denominator, so a node whose entire inflow -- or entire
#' outflow -- is zero gets \code{NaN} for its y position. Worse, the \code{NaN}
#' propagates: its neighbours average over it on the next relaxation pass, and
#' in a four-node reproduction three of the four nodes ended up at \code{NaN}.
#'
#' Flooring exact zeros at a sub-pixel fraction of the largest width keeps the
#' weighted averages defined while remaining invisible (1e-9 of a 500px canvas).
#' The alternative -- dropping the links -- is what caused the column-collision
#' problem these zero-width links exist to prevent.
#'
#' @param links The link table, after \code{.scale_sankey_links()}.
#' @return \code{links} with exact-zero values replaced by a tiny positive one.
#' @noRd
.floor_sankey_zero_widths <- function(links) {
  if (is.null(links) || !nrow(links) || is.null(links$value)) return(links)
  v <- links$value
  finite <- v[is.finite(v)]
  m <- if (length(finite)) max(finite) else 0
  eps <- if (is.finite(m) && m > 0) m * 1e-9 else 1e-9
  zero <- is.finite(v) & v == 0
  if (any(zero)) links$value[zero] <- eps
  links
}


#' Put the link widths of a LUCID Sankey on a readable scale
#'
#' A Sankey draws every link on ONE width scale, but a LUCID diagram stacks
#' coefficient blocks that are not on comparable scales: \eqn{G \to X} links
#' are multinomial log-odds, \eqn{X \to Z} links are cluster means of
#' (usually standardised) omics features, \eqn{X \to Y} links are outcome
#' effects, and a serial model's \eqn{X \to X} transition coefficients are
#' regressions on a posterior probability confined to \eqn{[0, 1]} and so run
#' an order of magnitude or two larger than everything else. Left raw, a single
#' transition link can be fifty times the width of every other link and crush
#' them all to hairlines.
#'
#' \code{"raw"} keeps width exactly proportional to \eqn{|effect|}, which is
#' the published convention and what \code{\link{plot.early_lucid}} has always
#' drawn; it warns when one block's magnitudes dwarf another's badly enough to
#' make the figure unreadable. \code{"within_block"} divides each block by its
#' own maximum, so widths are comparable \emph{within} a block (which
#' exposure matters most for cluster assignment, which omics feature separates
#' the clusters most) but not across blocks.
#'
#' @param links The stacked link data frame, carrying a \code{block} column.
#' @param how \code{"raw"} or \code{"within_block"}.
#' @return \code{links}, with \code{value} rescaled if asked.
#' @noRd
.scale_sankey_links <- function(links, how = "raw") {
  if (is.null(links$block) || all(is.na(links$block))) return(links)
  blocks <- split(seq_len(nrow(links)), links$block)
  maxima <- vapply(blocks, function(i) max(links$value[i], na.rm = TRUE), numeric(1))
  maxima <- maxima[is.finite(maxima) & maxima > 0]

  if (identical(how, "within_block")) {
    for (b in names(blocks)) {
      m <- max(links$value[blocks[[b]]], na.rm = TRUE)
      if (is.finite(m) && m > 0) {
        links$value[blocks[[b]]] <- links$value[blocks[[b]]] / m
      }
    }
    return(links)
  }

  # raw: say so when the figure will be illegible rather than let the user
  # publish a diagram whose smaller blocks have silently vanished.
  if (length(maxima) > 1L && max(maxima) / min(maxima) > 20) {
    big <- names(maxima)[which.max(maxima)]
    small <- names(maxima)[which.min(maxima)]
    warning(sprintf(
      paste0("Link widths span very different scales: the largest '%s' effect ",
             "is %.0fx the largest '%s' effect, so the smaller block will draw ",
             "as hairlines. Link width is proportional to |effect| and these ",
             "blocks are not on comparable scales (log-odds vs cluster means ",
             "vs, for a serial model, regressions on a posterior probability). ",
             "Use plot(fit, link_scale = \"within_block\") for a readable ",
             "figure, where width is relative within each block."),
      big, max(maxima) / min(maxima), small), call. = FALSE)
  }
  links
}


#' Which column each node of a rendered Sankey will be drawn in
#'
#' \code{networkD3} computes node columns in JavaScript at render time, so the
#' only way to check a diagram's layout from R is to reproduce the computation.
#' This is a faithful port of the bundled \code{sankey.js}'s
#' \code{computeNodeBreadths()} (a node's column is the longest path into it)
#' plus \code{moveSinksRight()}, which under \code{sinksRight = TRUE} moves
#' every node with no outgoing link to the final column and every node whose
#' targets are all sinks to the one before it.
#'
#' Used by the test suite to assert that no column mixes latent clusters with
#' omics features, which is the whole point of
#' \code{\link{plot.lucid_serial}}'s \code{omics} argument. Exposed as an
#' internal rather than duplicated in the tests so the check tracks whatever
#' the renderer is actually asked to do.
#'
#' @param p A widget returned by one of the \code{plot} methods.
#' @return A contingency table of column by node type.
#' @noRd
.sankey_columns <- function(p) {
  nd <- p$x$nodes
  lk <- p$x$links
  n <- nrow(nd)
  src <- lk$source + 1L
  tgt <- lk$target + 1L
  out <- split(tgt, factor(src, levels = seq_len(n)))
  x <- rep(0L, n)
  remaining <- seq_len(n)
  xi <- 0L
  while (length(remaining) && xi < n) {
    x[remaining] <- xi
    remaining <- unique(unlist(out[remaining], use.names = FALSE))
    xi <- xi + 1L
  }
  if (isTRUE(p$x$options$sinksRight)) {
    for (i in seq_len(n)) {
      if (!length(out[[i]])) {
        x[i] <- xi - 1L
      } else if (max(vapply(out[[i]], function(j) length(out[[j]]), integer(1))) == 0L) {
        x[i] <- xi - 2L
      }
    }
  }
  table(column = x, type = nd$group)
}


#' Collapse one omics block to a single dominant-feature column
#'
#' A serial chain cannot show every omics feature without wrecking its own
#' layout. networkD3 assigns a node's column from the longest path into it, so
#' stage \eqn{s}'s omics features (depth \eqn{s + 1}) land in the same column
#' as stage \eqn{s + 1}'s clusters -- on a six-stage fit, five of eight columns
#' mixed omics leaves with the next stage's clusters. Node columns cannot be set
#' explicitly through \code{networkD3::sankeyNetwork()} (it has no
#' \code{nodeAlign}/\code{nodeDepth} argument and strips any extra
#' \code{Nodes} column), so the only remedy is to change the link graph: give
#' each omics block ONE node and push the leaves right.
#'
#' For each cluster, the retained value is that cluster's \strong{largest}
#' mean in absolute value, keeping its sign. So the link width is the strongest
#' separation the block offers and the colour is that feature's direction. This
#' is a derived summary, not a coefficient -- stated in the method's docs --
#' and it matches the "separation" notion
#' \code{\link{plot_cluster_omic_profile}} ranks features by.
#'
#' @param mu A \code{K x M} matrix of cluster means for one omics block.
#' @return A \code{K x 1} matrix of signed dominant means.
#' @noRd
.sankey_dominant_mu <- function(mu) {
  mu <- as.matrix(mu)
  if (!nrow(mu) || !ncol(mu)) return(matrix(numeric(0), nrow = nrow(mu), ncol = 1L))
  matrix(vapply(seq_len(nrow(mu)), function(k) {
    v <- mu[k, ]
    v <- v[is.finite(v)]
    if (!length(v)) return(0)
    v[which.max(abs(v))]
  }, numeric(1)), ncol = 1L)
}


#' Render a set of Sankey links and typed nodes
#'
#' @param links A data frame of links (see \code{\link{.sankey_block}}).
#' @param node_groups A named character vector: node label -> one of
#'   "exposure", "lc", "biomarker", "outcome". Order sets the node order.
#' @param opts The \code{\link{.sankey_opts}} list.
#' @return A \code{\link[networkD3]{sankeyNetwork}} widget.
#' @noRd
.sankey_render <- function(links, node_groups, opts) {
  if (is.null(links) || !nrow(links)) {
    stop("This model has no non-zero associations to draw.", call. = FALSE)
  }
  links <- .scale_sankey_links(links, opts$link_scale)
  links <- .floor_sankey_zero_widths(links)
  # Keep only nodes an edge actually touches, in the given order.
  used <- unique(c(links$source, links$target))
  node_groups <- node_groups[names(node_groups) %in% used]
  nodes <- data.frame(name = names(node_groups),
                      group = as.factor(unname(node_groups)),
                      stringsAsFactors = FALSE)
  links$IDsource <- match(links$source, nodes$name) - 1
  links$IDtarget <- match(links$target, nodes$name) - 1
  color_scale <- data.frame(
    domain = c("exposure", "lc", "biomarker", "outcome", "TRUE", "FALSE"),
    range = c(opts$G_color, opts$X_color, opts$Z_color, opts$Y_color,
              opts$pos_link_color, opts$neg_link_color)
  )
  sankeyNetwork(Links = links, Nodes = nodes,
                Source = "IDsource", Target = "IDtarget",
                Value = "value", NodeID = "name",
                colourScale = JS(sprintf(
                  'd3.scaleOrdinal()
                         .domain(%s)
                         .range(%s)',
                  jsonlite::toJSON(color_scale$domain),
                  jsonlite::toJSON(color_scale$range))),
                LinkGroup = "group", NodeGroup = "group",
                sinksRight = isTRUE(opts$sinks_right),
                fontSize = opts$fontsize)
}


#' Make omics feature labels unique across layers or stages
#'
#' Two layers may legitimately carry the same feature name; in a Sankey diagram
#' that would silently merge them into one node and pool their links.
#'
#' @param names_list A list of per-block feature-name vectors.
#' @param prefixes One label per block.
#' @return The list, with names disambiguated only where they collide.
#' @noRd
.disambiguate_feature_names <- function(names_list, prefixes) {
  all_names <- unlist(names_list, use.names = FALSE)
  dup <- unique(all_names[duplicated(all_names)])
  lapply(seq_along(names_list), function(i) {
    nm <- names_list[[i]]
    clash <- nm %in% dup
    nm[clash] <- paste0(prefixes[i], ": ", nm[clash])
    nm
  })
}


#' Per-layer cluster coefficient matrix on the reference-coded scale
#'
#' A parallel layer's \code{res_Beta$Beta[[i]]} holds the non-reference rows
#' only (\code{nnet::multinom} output), so cluster 1 -- the reference, whose
#' coefficients are 0 by construction -- has to be restored before the rows can
#' be matched to cluster labels.
#'
#' @param beta_i One layer's coefficient matrix.
#' @param K_i That layer's number of clusters.
#' @return A \code{K_i} by \code{ncol} matrix with a zero first row.
#' @noRd
.beta_with_reference <- function(beta_i, K_i) {
  b <- as.matrix(beta_i)
  if (nrow(b) == K_i) return(b)
  if (nrow(b) == K_i - 1L) return(rbind(0, b))
  b
}


#' Visualize a parallel-integration LUCID model through a Sankey diagram
#' @description
#' Draws the fitted model as a Sankey diagram, in the same visual language as
#' \code{\link{plot.early_lucid}}: exposures flow into each omics layer's own
#' latent clusters, those clusters flow on into that layer's omics features,
#' and every layer's clusters flow into the shared outcome. Link width is the
#' magnitude of the estimated association and link colour its sign.
#'
#' Because a parallel model has one latent variable per layer, cluster nodes
#' are labelled with their layer -- the layer's own name when \code{Z} is a
#' named list, otherwise \code{"Layer 1"}, \code{"Layer 2"}, ... -- and an
#' omics feature name that occurs in more than one layer is prefixed with its
#' layer so the two stay distinct nodes.
#'
#' @param x A LUCID model fitted with \code{lucid_model = "parallel"}.
#' @param ... Appearance options; see \code{\link{plot.early_lucid}}.
#'   \code{link_scale = "within_block"} is often necessary here: see that
#'   method's \code{link_scale} entry for why.
#' @return An HTML widget created by \code{\link[networkD3]{sankeyNetwork}}.
#' @export
#' @examples
#' G <- sim_data$G[1:150, ]
#' Z <- list(sim_data$Z[1:150, 1:5], sim_data$Z[1:150, 6:10])
#' Y <- sim_data$Y_normal[1:150, , drop = FALSE]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y, lucid_model = "parallel",
#'                       family = "normal", K = c(2, 2), seed = 1008,
#'                       max_itr = 20, max_tot.itr = 50)
#' plot(fit)
plot.lucid_parallel <- function(x, ...) {
  if (!inherits(x, "lucid_parallel")) {
    stop("`x` must be a fitted lucid_parallel model (from lucid() or ",
         "estimate_lucid() with lucid_model = 'parallel').", call. = FALSE)
  }
  opts <- .sankey_opts(list(...))
  K <- as.integer(x$K)
  nOmics <- length(K)
  layer_labels <- .layer_labels(x$Z, nOmics)
  # Consistent spacing throughout the label ("methyl Cluster 2", not
  # "methyl Cluster2"): these strings are the figure's axis labels.
  cluster_labels <- lapply(seq_len(nOmics), function(i) {
    paste0(layer_labels[i], " Cluster ", seq_len(K[i]))
  })
  z_names <- .disambiguate_feature_names(
    lapply(seq_len(nOmics), function(i) {
      nm <- x$var.names$Znames[[i]]
      if (is.null(nm)) paste0("Z", i, "_", seq_len(ncol(as.matrix(x$res_Mu[[i]])))) else nm
    }),
    layer_labels
  )

  beta_list <- x$res_Beta$Beta %||% x$res_Beta
  links <- NULL
  for (i in seq_len(nOmics)) {
    b <- .beta_with_reference(beta_list[[i]], K[i])
    g_names <- colnames(b)
    g_names <- if (is.null(g_names)) {
      c("intercept", x$var.names$Gnames)[seq_len(ncol(b))]
    } else {
      g_names
    }
    # Drop the intercept column: it is a cluster's baseline, not an exposure
    # effect, so it has no source node to flow from.
    links <- rbind(links,
                   .sankey_block(b[, -1, drop = FALSE],
                                 source_names = g_names[-1],
                                 target_names = cluster_labels[[i]],
                                 block = "exposure -> cluster"))
    links <- rbind(links,
                   .sankey_block(as.matrix(x$res_Mu[[i]]),
                                 source_names = cluster_labels[[i]],
                                 target_names = z_names[[i]],
                                 flip = TRUE,
                                 block = "cluster -> omics"))
  }

  # Cluster -> outcome. The parallel outcome model is additive across layers
  # with every layer's cluster 1 as the shared reference, so the intercept and
  # any covariate coefficients are not cluster effects and are left out.
  y_name <- x$var.names$Ynames %||% "outcome"
  if (isTRUE(x$useY)) {
    gamma <- parallel_delta_coef(x$res_Gamma$Gamma)
    for (i in seq_len(nOmics)) {
      eff <- vapply(seq_len(K[i]), function(k) {
        # Cluster 1 is the reference and has no coefficient at all, so test
        # for the NAME: `[[` on an atomic vector with an absent name is an
        # error ("subscript out of bounds"), not NULL.
        nm <- paste0("Layer", i, "_LC", k)
        if (nm %in% names(gamma) && is.finite(gamma[[nm]])) gamma[[nm]] else 0
      }, numeric(1))
      links <- rbind(links,
                     .sankey_block(matrix(eff, ncol = 1L),
                                   source_names = cluster_labels[[i]],
                                   target_names = y_name[1],
                                   flip = TRUE,
                                   block = "cluster -> outcome"))
    }
  }

  node_groups <- c(
    stats::setNames(rep("exposure", length(x$var.names$Gnames)),
                    x$var.names$Gnames),
    stats::setNames(rep("lc", length(unlist(cluster_labels))),
                    unlist(cluster_labels)),
    stats::setNames(rep("biomarker", length(unlist(z_names))),
                    unlist(z_names)),
    stats::setNames("outcome", y_name[1])
  )
  .sankey_render(links, node_groups, opts)
}


#' Visualize a serial-integration LUCID model through a Sankey diagram
#' @description
#' Draws the fitted model as a Sankey diagram in the same visual language as
#' \code{\link{plot.early_lucid}}, following the serial chain left to right:
#' exposures flow into stage 1's latent clusters, each stage's clusters flow
#' into the next stage's clusters (the transition coefficients), and the final
#' stage's clusters flow into the outcome.
#'
#' By default the omics features are \strong{not} drawn, so the figure is the
#' pathway alone -- which is what a serial model exists to express. That is
#' deliberate; see the section below for why a serial chain cannot simply draw
#' them alongside. The omics arm is available through the \code{omics}
#' argument, or per feature and per stage through
#' \code{\link{plot_cluster_omic_profile}}.
#'
#' A stage that is itself a parallel sub-model contributes one cluster node set
#' per layer, and (in the modes that draw omics) a feature name occurring in
#' more than one stage is prefixed with its stage so the two stay distinct.
#'
#' @section How the omics features are drawn, and why it matters:
#' A Sankey assigns each node a column from the longest path into it, and that
#' is not something \code{networkD3} lets a caller override (it exposes no
#' \code{nodeAlign}/\code{nodeDepth} argument and drops any extra
#' \code{Nodes} column). For a serial chain this collides: stage \eqn{s}'s
#' omics features sit at the same depth as stage \eqn{s + 1}'s clusters, so on
#' a six-stage fit five of eight columns mixed omics leaves with the next
#' stage's cluster nodes. The \code{omics} argument decides how to avoid that:
#'
#' \describe{
#'   \item{\code{"none"}}{\strong{The default.} Draw the chain only:
#'     \eqn{G \to X_1 \to \ldots \to X_m \to Y}, one kind of node per
#'     column. The omics arm is left to
#'     \code{\link{plot_cluster_omic_profile}}, which returns one panel per
#'     stage for a serial fit and ranks each stage's features by how strongly
#'     they separate its clusters.}
#'   \item{\code{"aggregate"}}{One omics node per stage (per stage \emph{and}
#'     layer when the stage is a parallel sub-model), labelled with its feature
#'     count, and all of them pushed into a terminal column, so the chain's
#'     columns still hold clusters only. The link to an aggregate node carries,
#'     for each cluster, that cluster's \strong{largest} mean in absolute
#'     value, keeping its sign: the width is the strongest separation the block
#'     offers and the colour is that feature's direction. It is a derived
#'     summary, not a coefficient, and matches the "separation" notion
#'     \code{\link{plot_cluster_omic_profile}} ranks features by.}
#'   \item{\code{"features"}}{Every feature keeps its own node, also pushed
#'     into a terminal column, so nothing is aggregated or dropped. No column
#'     mixes kinds, but the terminal column is as tall as the total feature
#'     count (37 nodes on the six-stage example).}
#'   \item{\code{"per_stage"}}{Every feature hanging off its own stage, as in
#'     the first release that could draw a serial diagram at all. Kept
#'     reachable, but note that this is the mode whose columns mix clusters with
#'     the previous stage's omics.}
#' }
#'
#' Serial figures also default to \code{link_scale = "within_block"}, where the
#' other methods default to \code{"raw"}. A serial model's cluster-to-cluster
#' transition coefficients regress on a posterior probability confined to
#' \eqn{[0, 1]}, so on one shared width scale they run tens of times wider
#' than any exposure or outcome effect -- 73x on this package's own example
#' data -- and flatten the rest of the chain to hairlines. Pass
#' \code{link_scale = "raw"} to see the unscaled widths, and the warning that
#' explains them.
#'
#' @param x A LUCID model fitted with \code{lucid_model = "serial"}.
#' @param ... Appearance options; see \code{\link{plot.early_lucid}}. Two are
#'   especially relevant here: \code{omics}, which selects one of the four
#'   layouts described above (default \code{"none"}), and \code{link_scale},
#'   which defaults to \code{"within_block"} for a serial figure rather than
#'   the \code{"raw"} the other methods use -- see above for why.
#' @return An HTML widget created by \code{\link[networkD3]{sankeyNetwork}}.
#' @seealso \code{\link{plot_cluster_omic_profile}} for the omics-by-cluster
#'   view, which \code{omics = "none"} defers to.
#' @export
#' @examples
#' G <- sim_data$G[1:150, ]
#' Z <- list(sim_data$Z[1:150, 1:5], sim_data$Z[1:150, 6:10])
#' Y <- sim_data$Y_normal[1:150, , drop = FALSE]
#' fit <- estimate_lucid(G = G, Z = Z, Y = Y, lucid_model = "serial",
#'                       family = "normal", K = list(2, 2), seed = 1008,
#'                       max_itr = 20, max_tot.itr = 50)
#' plot(fit)
#'
#' # bring the omics arm into the figure: one node per stage, or every feature
#' plot(fit, omics = "aggregate")
#' plot(fit, omics = "features")
#'
#' # unscaled link widths (warns: the transitions dwarf the other blocks)
#' plot(fit, link_scale = "raw")
plot.lucid_serial <- function(x, ...) {
  if (!inherits(x, "lucid_serial")) {
    stop("`x` must be a fitted lucid_serial model (from lucid() or ",
         "estimate_lucid() with lucid_model = 'serial').", call. = FALSE)
  }
  # Serial-only default: raw widths are effectively never readable for a chain,
  # because the transition coefficients regress on a posterior probability
  # confined to [0, 1] and so run tens of times larger than any exposure or
  # outcome effect (73x on the package's own example data). Set it here rather
  # than in .sankey_opts(), whose link_scale default is shared with
  # plot.early_lucid() -- that figure matches the published R Journal
  # convention and must keep "raw".
  .args <- list(...)
  if (is.null(.args$link_scale)) .args$link_scale <- "within_block"
  opts <- .sankey_opts(.args)
  subs <- x$submodel
  n_stage <- length(subs)
  if (n_stage < 1L) {
    stop("This serial model has no stages to draw.", call. = FALSE)
  }
  # "Stage 1", matching .layer_labels()'s "Layer 1", so a label that combines
  # both does not read "Stage1 Layer 1".
  stage_labels <- paste0("Stage ", seq_len(n_stage))

  # Per stage: one cluster-label vector per latent variable (one for an early
  # stage, one per layer for a parallel stage), and the matching omics blocks.
  stage_clusters <- vector("list", n_stage)
  stage_z_names <- vector("list", n_stage)
  stage_mu <- vector("list", n_stage)
  # The name of each omics BLOCK (stage, or stage + layer), used to label an
  # aggregated omics node.
  stage_block_labels <- vector("list", n_stage)
  for (s in seq_len(n_stage)) {
    sm <- subs[[s]]
    if (inherits(sm, "lucid_parallel")) {
      Ks <- as.integer(sm$K)
      lab <- .layer_labels(sm$Z, length(Ks))
      stage_clusters[[s]] <- lapply(seq_along(Ks), function(i) {
        paste0(stage_labels[s], " ", lab[i], " Cluster ", seq_len(Ks[i]))
      })
      stage_block_labels[[s]] <- paste0(stage_labels[s], " ", lab)
      stage_mu[[s]] <- lapply(sm$res_Mu, as.matrix)
      stage_z_names[[s]] <- lapply(seq_along(Ks), function(i) {
        nm <- sm$var.names$Znames[[i]]
        if (is.null(nm)) paste0("S", s, "L", i, "_", seq_len(ncol(stage_mu[[s]][[i]]))) else nm
      })
    } else {
      Ks <- as.integer(sm$K)
      stage_clusters[[s]] <- list(paste0(stage_labels[s], " Cluster ", seq_len(Ks)))
      stage_block_labels[[s]] <- stage_labels[s]
      stage_mu[[s]] <- list(as.matrix(sm$res_Mu))
      nm <- sm$var.names$Znames
      stage_z_names[[s]] <- list(
        if (is.null(nm)) paste0("S", s, "_", seq_len(ncol(stage_mu[[s]][[1]]))) else nm
      )
    }
  }
  # Apply the `omics` mode. See .sankey_dominant_mu() for why a serial chain
  # cannot simply draw every feature, and the method's docs for the four modes.
  if (identical(opts$omics, "aggregate")) {
    for (s in seq_len(n_stage)) {
      for (i in seq_along(stage_mu[[s]])) {
        n_feat <- ncol(stage_mu[[s]][[i]])
        stage_mu[[s]][[i]] <- .sankey_dominant_mu(stage_mu[[s]][[i]])
        stage_z_names[[s]][[i]] <- sprintf("%s omics (%d feature%s)",
                                           stage_block_labels[[s]][i], n_feat,
                                           if (n_feat == 1L) "" else "s")
      }
    }
  } else if (identical(opts$omics, "none")) {
    for (s in seq_len(n_stage)) {
      stage_mu[[s]] <- lapply(stage_mu[[s]], function(m) m[, 0, drop = FALSE])
      stage_z_names[[s]] <- lapply(stage_z_names[[s]], function(nm) character(0))
    }
  }
  # Push the omics leaves out of the chain's columns for every mode that still
  # draws them. "per_stage" deliberately does not, which is what makes its
  # columns mix (kept reachable for continuity with 3.3.0's first release).
  opts$sinks_right <- opts$omics %in% c("aggregate", "features")

  flat_z <- .disambiguate_feature_names(
    unlist(stage_z_names, recursive = FALSE),
    rep(stage_labels, vapply(stage_z_names, length, integer(1)))
  )
  # Put the disambiguated names back into their per-stage, per-layer shape.
  pos <- 0L
  for (s in seq_len(n_stage)) {
    for (i in seq_along(stage_z_names[[s]])) {
      pos <- pos + 1L
      stage_z_names[[s]][[i]] <- flat_z[[pos]]
    }
  }

  links <- NULL
  for (s in seq_len(n_stage)) {
    sm <- subs[[s]]
    # Sources feeding this stage's clusters: the exposures for stage 1, the
    # previous stage's non-reference clusters from stage 2 on (that stage's
    # "G" is the previous stage's cluster probabilities).
    src_names <- if (s == 1L) {
      x$var.names$Gnames
    } else {
      # Cluster 1 of each upstream latent variable is the reference and
      # contributes no column, matching extract_nonref_pip().
      unlist(lapply(stage_clusters[[s - 1L]], function(lab) lab[-1]))
    }
    beta_list <- if (inherits(sm, "lucid_parallel")) {
      sm$res_Beta$Beta %||% sm$res_Beta
    } else {
      list(sm$res_Beta)
    }
    for (i in seq_along(stage_clusters[[s]])) {
      b <- .beta_with_reference(beta_list[[i]], length(stage_clusters[[s]][[i]]))
      n_src <- max(0L, ncol(b) - 1L)
      nm <- if (length(src_names) >= n_src) src_names[seq_len(n_src)] else {
        c(src_names, paste0("source", seq_len(n_src - length(src_names))))
      }
      links <- rbind(links,
                     .sankey_block(b[, -1, drop = FALSE],
                                   source_names = nm,
                                   target_names = stage_clusters[[s]][[i]],
                                   block = if (s == 1L) "exposure -> cluster" else
                                     "cluster -> cluster (transition)"))
      if (s > 1L) {
        # Zero-width transition links OUT of each upstream REFERENCE cluster.
        # Stage s's predictor is the vector of stage s-1's NON-reference
        # cluster probabilities -- the reference cluster's contribution is
        # absorbed into the intercept, i.e. fixed at zero -- so it has no
        # transition coefficient and therefore no outgoing link. That makes its
        # only targets its own omics, and networkD3's moveSinksRight() rule
        # ("if all my targets are sinks, I belong near the right edge") then
        # drags it out of its own stage's column: on a 6-stage fit every
        # reference cluster piled into the second-from-right column, splitting
        # each stage's clusters across two columns. Drawing the fixed-at-zero
        # contribution as a zero-width link keeps the node in its own stage.
        # Same remedy as the inflow case in .sankey_block()'s @return.
        ref_up <- vapply(stage_clusters[[s - 1L]], function(lab) lab[1],
                         character(1))
        links <- rbind(links,
                       .sankey_block(
                         matrix(0, nrow = length(stage_clusters[[s]][[i]]),
                                ncol = length(ref_up)),
                         source_names = ref_up,
                         target_names = stage_clusters[[s]][[i]],
                         block = "cluster -> cluster (transition)"))
      }
      links <- rbind(links,
                     .sankey_block(stage_mu[[s]][[i]],
                                   source_names = stage_clusters[[s]][[i]],
                                   target_names = stage_z_names[[s]][[i]],
                                   flip = TRUE,
                                   block = "cluster -> omics"))
    }
  }

  # Final stage -> outcome.
  y_name <- x$var.names$Ynames %||% "outcome"
  last <- subs[[n_stage]]
  if (isTRUE(x$useY)) {
    if (inherits(last, "lucid_parallel")) {
      gamma <- parallel_delta_coef(last$res_Gamma$Gamma)
      Ks <- as.integer(last$K)
      for (i in seq_along(Ks)) {
        eff <- vapply(seq_len(Ks[i]), function(k) {
          # See the parallel method: absent name, not NULL, for the reference.
          nm <- paste0("Layer", i, "_LC", k)
          if (nm %in% names(gamma) && is.finite(gamma[[nm]])) gamma[[nm]] else 0
        }, numeric(1))
        links <- rbind(links,
                       .sankey_block(matrix(eff, ncol = 1L),
                                     source_names = stage_clusters[[n_stage]][[i]],
                                     target_names = y_name[1], flip = TRUE,
                                     block = "cluster -> outcome"))
      }
    } else {
      g <- as.numeric(last$res_Gamma$beta)
      Ks <- as.integer(last$K)
      eff <- rep(0, Ks)
      if (length(g) >= Ks) eff <- g[seq_len(Ks)]
      eff[1] <- 0  # cluster 1 is the reference: its level is the intercept
      links <- rbind(links,
                     .sankey_block(matrix(eff, ncol = 1L),
                                   source_names = stage_clusters[[n_stage]][[1]],
                                   target_names = y_name[1], flip = TRUE,
                                   block = "cluster -> outcome"))
    }
  }

  node_groups <- c(
    stats::setNames(rep("exposure", length(x$var.names$Gnames)),
                    x$var.names$Gnames),
    stats::setNames(rep("lc", length(unlist(stage_clusters))),
                    unlist(stage_clusters)),
    stats::setNames(rep("biomarker", length(unlist(stage_z_names))),
                    unlist(stage_z_names)),
    stats::setNames("outcome", y_name[1])
  )
  .sankey_render(links, node_groups, opts)
}
