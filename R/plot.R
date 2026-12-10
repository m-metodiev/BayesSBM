#' Choose distinguishable fills for numbered clusters
#'
#' Light fills keep graph-supplied labels legible.
#'
#' @param n Number of cluster colors required.
#' @return Character vector of cluster colors in display order.
#' @noRd
.map_colors <- function(n) {
  colors <- c("#85BDE0", "#F0BD57", "#B6A0DB", "#D8DDE2", "#DA9C64",
              "#97A2C7", "#FFE4A0", "#D5BDE7", "#B9DDF0", "#C0AE99")
  if (n <= length(colors)) return(colors[seq_len(n)])
  grDevices::colorRampPalette(colors)(n)
}

#' Assign display labels, fills and shapes to fitted clusters
#'
#' @param G Number of fitted clusters.
#' @return Data frame with one-based label, color and shape columns.
#' @noRd
.group_style <- function(G) {
  data.frame(label=seq_len(G), color=.map_colors(G),
             shape=rep(.cluster_shapes,length.out=G))
}

#' Recover the displayed partition from a current or legacy fit
#'
#' @param fit Fit containing the retained draws or model summary needed here.
#' @return Zero-based cluster assignments in fitted vertex order.
#' @noRd
.display_membership <- function(fit) {
  membership <- fit[["membership"]]
  if (is.null(membership) || is.matrix(membership))
    return(as.integer(.restricted_map(fit)))
  membership
}

#' Separate overlapping node symbols in layout coordinates
#'
#' Move touching symbols apart, keeping the midpoint of each pair fixed.
#'
#' @param xy Two-column node coordinates in fitted order.
#' @param size Vertex sizes in igraph plotting units.
#' @param xlim Optional horizontal coordinate limits.
#' @param ylim Optional vertical coordinate limits.
#' @return Two-column matrix of adjusted coordinates.
#' @noRd
.space_nodes <- function(xy, size, xlim=NULL, ylim=NULL) {
  n <- nrow(xy)
  radius <- rep_len(size,n)*1.15/200
  # Keep the outer edge of each symbol inside explicit limits when both axes are fixed.
  bound <- function(xy) {
    if (is.null(xlim) || is.null(ylim)) return(xy)
    for (axis in 1:2) {
      lim <- if (axis==1L) xlim else ylim
      room <- pmax(0,diff(lim)/2-radius)
      xy[,axis] <- pmin(mean(lim)+room,pmax(mean(lim)-room,xy[,axis]))
    }
    xy
  }
  xy <- bound(xy)
  if (n<2L || n>200L) return(xy)
  separation <- outer(radius,radius,"+")+.03
  for (pass in seq_len(20L)) {
    distances <- as.matrix(stats::dist(xy))
    pairs <- which(upper.tri(distances) & separation-distances>.001,arr.ind=TRUE)
    if (!nrow(pairs)) break
    for (k in seq_len(nrow(pairs))) {
      i <- pairs[k,1]
      j <- pairs[k,2]
      delta <- xy[i,]-xy[j,]
      distance <- sqrt(sum(delta^2))
      direction <- if (distance>0) delta/distance else c(1,0)
      shift <- direction*max(0,separation[i,j]-distance)/2
      xy[i,] <- xy[i,]+shift
      xy[j,] <- xy[j,]-shift
    }
    xy <- bound(xy)
  }
  xy
}

#' Choose graph coordinates and reserve space for node symbols
#'
#' @param graph igraph network in fitted vertex order.
#' @param args List of graphical overrides from the caller.
#' @param size igraph vertex sizes used to pad the layout.
#' @return List of igraph layout and optional frame arguments.
#' @noRd
.network_plot_layout <- function(graph,args,size) {
  if (!is.null(args$layout)) return(list())
  if ("layout" %in% igraph::graph_attr_names(graph) ||
      all(c("x","y") %in% igraph::vertex_attr_names(graph)))
    return(list(layout=igraph::layout_nicely(graph)))

  xy <- withr::with_seed(42L, {
    if (igraph::vcount(graph)<=200L) igraph::layout_with_graphopt(graph)
    else igraph::layout_with_fr(graph,weights=NA)
  })
  # User-specified frames and overlays use igraph's coordinate conventions.
  if (isTRUE(args$add) || any(c("rescale","xlim","ylim","asp","margin") %in% names(args)) ||
      isTRUE(args$vertex.size.scaling) || !is.numeric(size) || any(!is.finite(size)))
    return(list(layout=xy))
  panel <- graphics::par("pin")
  extent <- panel/min(panel)
  xy <- igraph::norm_coords(xy,-extent[1],extent[1],-extent[2],extent[2])
  xy <- .space_nodes(xy,size)
  pad <- c(-1,1)*max(size)*1.15/200
  list(layout=xy, rescale=FALSE,
       xlim=range(-extent[1],extent[1],xy[,1])+pad,
       ylim=range(-extent[2],extent[2],xy[,2])+pad)
}

#' Plot a fitted network, cluster atlas, tie probability matrix or metagraph
#'
#' Draw the fitted partition at the vertex or cluster level. The overview combines
#' the cluster atlas and the matrix of observed tie percentages.
#'
#' @rdname plot.BayesSBM_fit
#' @param fit A single \code{ClustSBM} fit, a collection of fits, or the
#' weighted igraph object stored in a fit's \code{metagraph} field.
#' @param G Optional fitted cluster count. An explicit count
#' selects the first matching fit and works without evidence estimates. For a
#' single fit or stored metagraph, the count must match its number of clusters.
#' @param x A fit returned by \code{ClustSBM}.
#' @param main Optional plot title. For a collection with automatic model selection, the default identifies the selected cluster count.
#' @param y Optional positional cluster count for a collection, as in
#' \code{plot(fits, 6)}. Unused for a single fit.
#' @param ... For network and metagraph plots, graphical arguments passed to igraph.
#' The overview, atlas and matrix accept \code{main}. The atlas also accepts
#' \code{layout}, a two-column coordinate matrix in fitted vertex order or a
#' function of the graph returning one. In automatic mode, passing igraph
#' styling arguments such as \code{vertex.label} selects the network view.
#' @param graph The graph stored in the fit. For older saved fits, supply the
#' original igraph object in the fitted vertex order.
#' @param type The default \code{"auto"} draws the network below 100 nodes and a
#' cluster atlas at 100 nodes or more.
#' Select \code{"overview"} for the combined view at any size, or \code{"atlas"}
#' or \code{"matrix"} for either view alone. Use \code{"network"} for the
#' individual-vertex plot or \code{"metagraph"} for a vertex per cluster.
#' @return The plotted fit, invisibly. With a collection this is the selected
#' fit. With a stored metagraph this is the supplied igraph object.
#' @details Uses the stored \code{membership} vector chosen by \code{membership_method}
#' during fitting. The individual-vertex plot draws each vertex in the color of its selected cluster, with
#' a matching shape in the legend. The first 20 clusters have distinct node shapes.
#' The shapes repeat in the same order for larger cluster counts. Displayed cluster numbers start at 1.
#' Call \code{plot_metagraph(fit)} to draw one vertex per cluster. For a
#' collection, use \code{plot_metagraph(fits, 6)} to request six clusters.
#' The metagraph shows each cluster as a circle with its number inside and its color from the network plot.
#' Call \code{plot_connectivity_matrix(fit)} or \code{plot_connectivity_matrix(fits, 6)}
#' to draw tie probabilities in percent, with the number of assigned nodes beside each cluster row.
#' By default, vertex text comes only from
#' the graph's \code{label} vertex attribute. Vertices without labels are blank.
#' The default network and metagraph plots measure each label on the current
#' graphics device and enlarge its node so the text fits inside the cluster
#' shape with padding. This accounts for glyph widths, line breaks and the
#' label font size. An explicit \code{vertex.size} takes precedence.
#' The default network view fits the layout to the plotting panel. For automatically positioned networks with up to 200
#' vertices it also separates touching symbols. A layout stored on the graph or
#' supplied in the plot call takes precedence. Repeated automatic layouts use
#' the same seed and preserve the caller's random-number state.
#' Directed networks have arrowheads in the individual-vertex view.
#'
#' The overview uses a single graphics page. The full-network atlas panel draws all
#' ties as lines. Each cluster panel highlights its assigned nodes on the same
#' layout. The automatic DrL layout uses an
#' undirected copy of the network and preserves the random-number state.
#' Cluster numbers start at 1, including empty fitted clusters. The matrix shows
#' the observed fraction of possible ties for the displayed partition, as a
#' percentage. Rows are senders and columns are receivers for directed graphs.
#' Undirected matrices are symmetric. Self-pairs are excluded. By convention, the diagonal of a
#' one-node cluster is shown as 100 percent. Gray N/A cells involve an empty cluster. When there is room, \code{plot_connectivity_matrix()} labels every cell. The explicit overview and matrix views label cells at or above 1 percent.
#'
#' For a collection, \code{plot(fits)}, \code{plot_metagraph(fits)} and
#' \code{plot_connectivity_matrix(fits)} select
#' the largest finite log marginal likelihood. When some estimates are missing,
#' a message identifies those cluster counts and the title qualifies the comparison.
#' When all estimates are unavailable, the plot displays the first requested fit.
#' Exact ties also select the first fit in the requested order. Use \code{plot(fits, G = 6)}
#' to draw a specific clustering regardless of its marginal likelihood.
#' @examples
#' fit <- ClustSBM(igraph::make_ring(8), G = 2, iterations = 20, burnin = 5,
#'                 estimate_evidence = FALSE)
#' plot(fit)
#' plot_metagraph(fit)
#' plot_connectivity_matrix(fit)
#' @importFrom graphics plot
#' @export
plot.BayesSBM_fit <- function(x, y, ..., graph=x[["graph"]],
                              type=c("auto","network","metagraph","overview","atlas","matrix")) {
  type <- match.arg(type)
  if (type=="metagraph") return(invisible(plot_metagraph(x,...)))
  assigned <- .display_membership(x)+1L
  if (is.null(graph))
    stop("This saved fit has no graph. Supply the original igraph object with plot(fit, graph = g).")
  if (!igraph::is_igraph(graph) || igraph::vcount(graph)!=length(assigned))
    stop("Supply an igraph graph with the fitted vertices in their original order.")

  G <- if (is.null(x$metagraph)) max(assigned) else igraph::vcount(x$metagraph)
  args <- list(...)
  if (type=="auto") {
    custom_network <- length(args) && (is.null(names(args)) ||
                      any(!names(args) %in% c("main","layout")))
    type <- if (length(assigned)>=100L && !custom_network) "atlas" else "network"
  }
  if (type=="network") {
    .draw_sbm_graph(graph,assigned,G,"network",...)
  } else {
    .plot_cluster_overview(graph,assigned,G,x$metagraph,type,...)
  }
  invisible(x)
}

#' Validate an optional cluster count for plotting
#'
#' @param G Optional requested cluster count. NULL requests automatic selection where
#'   applicable.
#' @return NULL for valid input. Signals an error for an invalid count.
#' @noRd
.check_plot_count <- function(G) {
  if (!is.null(G) && (!is.null(dim(G)) || !.count(G)))
    stop("G must be a single positive integer.")
}

#' Locate a requested cluster count in a fitted collection
#'
#' @param fits Collection of fits in requested cluster-count order.
#' @param G Number of fitted clusters.
#' @return One-based index of the first matching fit.
#' @noRd
.fit_index_for_count <- function(fits, G) {
  index <- match(as.character(as.integer(G)),names(fits))
  if (is.na(index))
    stop("No fit for G = ",G,". Available cluster counts: ",paste(unique(names(fits)),collapse=", "),".")
  index
}

#' Resolve the fit and cluster graph for either cluster-level plot
#'
#' @param fit Fit containing the retained draws or model summary needed here.
#' @param G Optional requested cluster count. NULL requests automatic selection where
#'   applicable.
#' @return List containing fit, graph and an optional selection title.
#' @noRd
.metagraph_plot_data <- function(fit,G) {
  .check_plot_count(G)
  title <- NULL
  if (inherits(fit,"BayesSBM_fits")) {
    selected <- .select_plot_fit(fit,G)
    if (is.null(G)) title <- selected$title
    fit <- selected$fit
  }
  if (inherits(fit,"BayesSBM_fit")) {
    graph <- fit[["metagraph"]]
    if (!igraph::is_igraph(graph)) stop("This fit has no metagraph.")
  } else if (igraph::is_igraph(fit) && "connection_probability" %in% igraph::graph_attr_names(fit)) {
    graph <- fit
  } else {
    stop("Supply a ClustSBM fit, a collection of fits, or its stored metagraph.")
  }
  count <- igraph::vcount(graph)
  if (!is.null(G) && G!=count)
    stop("This metagraph has ",count," clusters. Requested G = ",G,".")
  list(fit=fit,graph=graph,title=title)
}

#' Draw the weighted graph of fitted clusters
#'
#' @rdname plot.BayesSBM_fit
#' @export
plot_metagraph <- function(fit, G=NULL, ..., main=NULL) {
  view <- .metagraph_plot_data(fit,G)
  count <- igraph::vcount(view$graph)
  if (is.null(main)) main <- view$title
  .draw_sbm_graph(view$graph,seq_len(count),count,"metagraph",...,main=main)
  invisible(view$fit)
}

#' Draw observed tie percentages and fitted cluster sizes
#'
#' @rdname plot.BayesSBM_fit
#' @export
plot_connectivity_matrix <- function(fit, G=NULL, main=NULL) {
  view <- .metagraph_plot_data(fit,G)
  graph <- view$graph
  if (is.null(main)) main <- view$title
  margins <- graphics::par("mai")
  on.exit(graphics::par(mai=margins))
  graphics::par(mai=rep(.08,4))
  graphics::plot.new()
  dims <- graphics::par("pin")
  w <- dims[1]
  h <- dims[2]
  graphics::plot.window(c(0,w),c(0,h),xaxs="i",yaxs="i")
  scale <- min(1.25,w/3.6,h/3.6)
  if (length(main)) {
    graphics::text(w/2,h-.16*scale,main,font=2,cex=scale)
    h <- h-.35*scale
  }
  height <- min(h,w+.7*scale)
  y <- (h-height)/2
  graphics::text(w/2,y+height-.16*scale,"Tie probability (%)",font=2,cex=scale)
  sizes <- igraph::vertex_attr(graph,"group_size")
  rates <- .singleton_diagonal(igraph::graph_attr(graph,"connection_probability"), sizes)
  .draw_cluster_matrix(rates,igraph::is_directed(graph),0,y,w,height-.42*scale,scale,sizes)
  invisible(view$fit)
}

#' Draw the fitted network or metagraph on the active device
#'
#' @param graph igraph network in fitted vertex order.
#' @param assigned One-based cluster number for each fitted vertex.
#' @param G Number of fitted clusters.
#' @param type Requested plot view.
#' @param ... Graphical overrides passed to igraph.
#' @return NULL, invisibly.
#' @noRd
.draw_sbm_graph <- function(graph, assigned, G, type, ...) {
  n <- length(assigned)
  style <- .group_style(G)
  args <- list(...)
  labels <- igraph::vertex_attr(graph,"label")
  legend <- type=="network" && is.null(args$vertex.color) && is.null(args$vertex.shape) && !isTRUE(args$add)
  margins <- graphics::par("mai")
  available <- graphics::par("fin")
  if (!isTRUE(args$add)) {
    on.exit(graphics::par(mai=margins),add=TRUE)
    # A network needs little space for axes. Keep the caller's margins when
    # axis text is requested and reserve enough room for the cluster key.
    if (!isTRUE(args$axes) && is.null(args$xlab) && is.null(args$ylab) && is.null(args$sub))
      margins_used <- c(.10,.12,if (length(args$main)) .44 else .12,.12)
    else margins_used <- margins
    if (legend) {
      key <- style[sort(unique(assigned)), ]
      width <- available[1]-sum(margins_used[c(2,4)])
      columns <- max(1L,min(5L,nrow(key),floor(width/.85)))
      rows <- ceiling(nrow(key)/columns)
      columns <- ceiling(nrow(key)/rows)
      margins_used[1] <- max(margins_used[1], .22*rows+.10)
    }
    graphics::par(mai=margins_used)
  }

  size <- max(3,min(14,82/sqrt(n)))
  label_font <- igraph::vertex_attr(graph,"label.font")
  if (is.null(label_font)) label_font <- 1L
  defaults <- list(vertex.color=style$color[assigned], vertex.shape=style$shape[assigned],
                   vertex.size=size, vertex.size2=.68*size, vertex.frame.color="#34444E",
                   vertex.label=if (is.null(labels)) NA_character_ else labels,
                   vertex.label.color="#142731", vertex.label.family=graphics::par("family"),
                   vertex.label.cex=1.05, vertex.label.font=label_font, vertex.label.angle=0, vertex.label.dist=0, edge.color="#9CA8B0",
                   edge.width=1, edge.arrow.size=.35)
  if (type == "metagraph") {
    # Keep proportional sizes and leave room between adjacent ring vertices.
    defaults$vertex.shape <- "circle"
    sizes <- igraph::vertex_attr(graph,"size")
    scale <- min(1, 145*sin(pi/max(2,n))/max(sizes))
    defaults$vertex.size <- sizes*scale
    defaults$vertex.size2 <- igraph::vertex_attr(graph,"size2")*scale
    defaults$edge.width <- igraph::edge_attr(graph,"width")
    defaults$vertex.label.cex <- 1.1
    defaults$layout <- igraph::layout_in_circle(graph)
    defaults$edge.color <- "#77868F"
    if (igraph::any_loop(graph)) {
      defaults$loop.size <- .72
      defaults$margin <- rep(.24,4)
    }
  } else {
    node_size <- if (is.null(args$vertex.size)) defaults$vertex.size else args$vertex.size
    defaults <- c(defaults,.network_plot_layout(graph,args,node_size))
  }
  params <- c(args,defaults[setdiff(names(defaults),names(args))])
  if (is.null(args$vertex.size) && !is.function(params$vertex.shape) &&
      !isTRUE(params$vertex.size.scaling) &&
      !any(vapply(params[startsWith(names(params),"vertex.label")],is.function,logical(1)))) {
    fitted_size <- .label_sizes(params,n)
    if (any(fitted_size>params$vertex.size)) {
      if (is.null(args$vertex.size2))
        params$vertex.size2 <- fitted_size*params$vertex.size2/params$vertex.size
      params$vertex.size <- fitted_size
      if (type=="network" && identical(defaults$rescale,FALSE))
        params$layout <- .space_nodes(params$layout,fitted_size,params$xlim,params$ylim)
    }
  }
  do.call(graphics::plot,c(list(x=graph),params))
  if (legend) {
    # Position the key in physical units so its symbols stay legible on resize.
    usr <- graphics::par("usr")
    for (i in seq_len(nrow(key))) {
      key_x <- mean(usr[1:2]) + graphics::xinch(((i-1L) %% columns-(columns-1)/2)*.85-.31)
      key_y <- usr[3]-graphics::yinch(.14+.22*((i-1L) %/% columns))
      outline <- .cluster_outlines[[match(key$shape[i],.cluster_shapes)]]
      graphics::polygon(key_x+graphics::xinch(.071)*outline[,1],key_y+graphics::yinch(.071)*outline[,2],
                        col=key$color[i],border="#20242A",xpd=NA)
      graphics::text(key_x+graphics::xinch(.115),key_y,paste("Cluster",key$label[i]),
                     adj=c(0,.5),cex=.76,xpd=NA)
    }
  }
  invisible(NULL)
}

#' Choose a requested fit or the largest available evidence estimate
#'
#' @param x Collection of fits in requested cluster-count order.
#' @param G Optional requested cluster count. NULL requests automatic selection where
#'   applicable.
#' @return List with the selected fit and a title describing the choice.
#' @noRd
.select_plot_fit <- function(x,G) {
  if (!length(x)) stop("There are no fitted models to plot.")
  if (!is.null(G)) {
    .check_plot_count(G)
    index <- .fit_index_for_count(x,G)
    title <- paste("G =", G)
  } else {
    scores <- .fit_log_evidence(x)
    available <- which(is.finite(scores))
    if (!length(available)) {
      index <- 1L
      title <- paste0("G = ", names(x)[index], " (first requested fit)")
      message("No finite marginal likelihood estimates. Showing the first requested fit, G = ",
              names(x)[index], ".")
    } else {
      index <- available[which.max(scores[available])]
      if (length(available) == length(x)) {
        title <- paste("Optimal number of clusters:", names(x)[index])
      } else {
        title <- paste0("G = ", names(x)[index], " (highest available log marginal likelihood)")
        message("Marginal likelihood unavailable for G = ", paste(names(x)[-available], collapse=", "),
                ". Showing G = ", names(x)[index], " among fits with finite estimates.")
      }
    }
  }
  list(fit=x[[index]],title=title)
}

#' Select one fitted cluster count for plotting
#'
#' @rdname plot.BayesSBM_fit
#' @export
plot.BayesSBM_fits <- function(x, y = NULL, ..., main = NULL, G = y) {
  selected <- .select_plot_fit(x,G)
  if (is.null(main)) main <- selected$title
  plot(selected$fit, ..., main = main)
}
