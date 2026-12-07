#' Normalize a common layout for all atlas panels
#'
#' Use the fitted vertex order and the same coordinates in every atlas panel.
#'
#' @param graph Original network in fitted vertex order.
#' @param layout Optional layout matrix or function. NULL uses graph coordinates or a
#'   reproducible automatic layout.
#' @return Centered two-column coordinates scaled to a maximum radius of one half.
#' @noRd
.atlas_coordinates <- function(graph, layout) {
  xy <- layout
  if (is.null(xy)) {
    xy <- igraph::graph_attr(graph,"layout")
    if (is.null(xy) && all(c("x","y") %in% igraph::vertex_attr_names(graph)))
      xy <- cbind(igraph::vertex_attr(graph,"x"),igraph::vertex_attr(graph,"y"))
  }
  if (is.function(xy)) xy <- xy(graph)
  if (is.null(xy)) {
    xy <- if (igraph::ecount(graph)==0) igraph::layout_in_circle(graph) else
      withr::with_seed(42L,igraph::layout_with_drl(
        igraph::as_undirected(graph,mode="collapse"),weights=NA,
        options=list(simmer.iterations=65)))
  }
  if (!is.matrix(xy) || !is.numeric(xy) || ncol(xy)!=2L ||
      nrow(xy)!=igraph::vcount(graph) || any(!is.finite(xy)))
    stop("Supply a finite two-column layout matrix in fitted vertex order.")
  for (j in 1:2) xy[,j] <- xy[,j]-mean(range(xy[,j]))
  radius <- max(abs(xy))
  if (radius>0) xy <- xy/(2*radius)
  xy
}

#' Calculate observed edge fractions for the displayed partition
#'
#' @param graph igraph network in fitted vertex order.
#' @param assigned One-based cluster number for each fitted vertex.
#' @param G Number of fitted clusters.
#' @param meta Stored cluster-level igraph object, if available.
#' @return Source-by-target matrix with singleton diagonals set to one and NA for empty clusters.
#' @noRd
.cluster_rates <- function(graph,assigned,G,meta) {
  size <- as.double(tabulate(assigned,G))
  if (!is.null(meta)) {
    rates <- igraph::graph_attr(meta,"connection_probability")
    if (!is.null(rates)) return(.singleton_diagonal(rates, size))
  }
  # Older fits can lack the metagraph. Work directly from the edge list.
  edges <- igraph::as_edgelist(graph,names=FALSE)
  counts <- matrix(tabulate(assigned[edges[,1]]+(assigned[edges[,2]]-1)*G,G*G),G,G)
  if (!igraph::is_directed(graph)) counts <- counts+t(counts)
  possible <- outer(size,size)
  diag(possible) <- diag(possible)-size
  rates <- counts/possible
  rates[possible==0] <- NA_real_
  .singleton_diagonal(rates, size)
}

#' Draw the whole network and one highlight panel per cluster
#'
#' The drawing units are inches, keeping node clouds and matrix cells square
#' on different devices and inside user-specified base graphics panels.
#'
#' @param graph igraph network in fitted vertex order.
#' @param assigned One-based cluster number for each fitted vertex.
#' @param G Number of fitted clusters.
#' @param xy Two-column node coordinates in fitted order.
#' @param x Left edge of the panel in inches.
#' @param y Bottom of the panel in inches.
#' @param w Width in inches.
#' @param h Height in inches.
#' @param scale Multiplier for text and spacing on the active device.
#' @return Draws on the active graphics device and returns NULL.
#' @noRd
.draw_cluster_atlas <- function(graph,assigned,G,xy,x,y,w,h,scale) {
  edges <- igraph::as_edgelist(graph,names=FALSE)
  panels <- G+1L
  cols <- min(panels,max(1L,round(sqrt(panels*w/h))))
  rows <- ceiling(panels/cols)
  cw <- w/cols
  ch <- h/rows
  side <- 0.93*min(cw,ch*0.83)
  label_cex <- min(0.82*scale,3.8*cw/8,1.3*ch)
  dot <- min(0.57,0.28*side)
  inks <- if (isTRUE(grDevices::dev.capabilities("semiTransparency")$semiTransparency))
    c("#172F4514","#234E7380","#CAD4DB96","#0068A8C8") else
    c("#E9EEF0","#8FA9B9","#DDE4E8","#2679AB")
  for (g in 0:G) {
    cx <- x+(g%%cols+0.5)*cw
    top <- y+h-(g%/%cols)*ch
    cy <- top-ch*0.57
    px <- cx+side*xy[,1]
    py <- cy+side*xy[,2]
    if (g==0) {
      graphics::segments(px[edges[,1]],py[edges[,1]],px[edges[,2]],py[edges[,2]],
                         col=inks[1],lwd=0.25)
      graphics::points(px,py,pch=16,cex=dot*0.48,col=inks[2])
      title <- "Full network"
    } else {
      graphics::points(px,py,pch=16,cex=dot*0.48,col=inks[3])
      member <- assigned==g
      graphics::points(px[member],py[member],pch=16,cex=dot,col=inks[4])
      title <- sprintf("Cluster %d",g)
    }
    graphics::text(cx,top-0.085*ch,title,cex=label_cex,font=2,col="#163449")
  }
}

#' Draw the cluster connectivity heat map and its probability key
#'
#' @param rates Matrix of observed tie fractions with source clusters in rows.
#' @param directed Whether source and target clusters are ordered.
#' @param x Left edge of the panel in inches.
#' @param y Bottom of the panel in inches.
#' @param w Width in inches.
#' @param h Height in inches.
#' @param scale Multiplier for text and spacing on the active device.
#' @param sizes Optional vector of node counts in cluster order.
#' @return Draws observed percentages on the active device and returns invisibly.
#' @noRd
.draw_cluster_matrix <- function(rates,directed,x,y,w,h,scale,sizes=NULL) {
  G <- nrow(rates)
  title <- if (directed) "Receiving cluster" else "Cluster"
  left <- 0.36*scale
  right <- 0.08*scale
  if (!is.null(sizes)) {
    counts <- format(sizes,big.mark=",",trim=TRUE)
    right <- right+max(graphics::strwidth(c("Nodes",counts),units="inches",cex=.75*scale))+.15*scale
  }
  side <- min(w-left-right,h-0.85*scale)
  cell <- side/G
  cx <- x+(w+left-right-side)/2+(seq_len(G)-0.5)*cell
  top <- y+h-0.39*scale
  cy <- top-(seq_len(G)-0.5)*cell
  palette <- c("#F4F7FA","#DBE8F0","#A6CCDF","#609BB9","#336E93","#17415D")
  breaks <- c(0,0.001,0.01,0.05,0.2)
  # Zero is a separate class; positive cut points belong to the higher bin.
  bins <- 1L+matrix(findInterval(as.vector(rates),breaks),G)
  bins[rates==0 & !is.na(rates)] <- 1L
  colors <- matrix(palette[bins],G)
  colors[is.na(rates)] <- "#CCC9C6"
  xx <- rep(cx,each=G)
  yy <- rep(cy,G)
  graphics::rect(xx-cell/2,yy-cell/2,xx+cell/2,yy+cell/2,
                 col=as.vector(colors),border=if (G<=40) "white" else NA,lwd=0.45)
  cex <- min(0.76*scale,cell*2.15)
  show <- is.finite(rates) & rates>=0.01
  if (!is.null(sizes)) show[] <- TRUE
  if (cex>=0.35 && any(show)) {
    value <- rates[show]
    labels <- ifelse(is.na(value),"N/A",ifelse(value==0,"0",
                     ifelse(value<.001,"<0.1",sprintf("%.1f",100*value))))
    graphics::text(xx[show],yy[show],labels,cex=cex,
                   col=ifelse(is.na(value) | value<0.05,"#102B3C","white"))
  }
  axis <- unique(c(seq(1L,G,by=max(1L,ceiling(0.16*scale/cell))),G))
  graphics::text(cx[axis],top+0.08*scale,axis,cex=0.68*scale)
  graphics::text(cx[1]-cell/2-0.10*scale,cy[axis],axis,cex=0.68*scale)
  if (!is.null(sizes)) {
    sx <- cx[G]+cell/2+right/2
    graphics::text(sx,top+.08*scale,"Nodes",cex=.75*scale,font=2)
    graphics::text(sx,cy,counts,cex=min(.75*scale,cell*2.15))
  }
  graphics::text(mean(cx),top+0.25*scale,title,cex=0.84*scale,font=2)
  graphics::text(cx[1]-cell/2-0.285*scale,mean(cy),
                 if (directed) "Sending cluster" else "Cluster",srt=90,cex=0.84*scale,font=2)
  keys <- c("0","<0.1","0.1-1","1-5","5-20","20-100")
  if (anyNA(rates)) {
    keys <- c(keys,"N/A")
    palette <- c(palette,"#CCC9C6")
  }
  kw <- min(w/length(keys),0.65*scale)
  kx <- x+w/2+(seq_along(keys)-(length(keys)+1)/2)*kw
  ky <- top-side-0.12*scale
  graphics::rect(kx-0.48*kw,ky-0.045*scale,kx+0.48*kw,ky+0.045*scale,
                 col=palette,border=NA)
  graphics::text(kx,ky-0.16*scale,keys,cex=min(0.62*scale,kw*1.35))
}

#' Lay out the cluster atlas, tie matrix or both
#'
#' @param graph igraph network in fitted vertex order.
#' @param assigned One-based cluster number for each fitted vertex.
#' @param G Number of fitted clusters.
#' @param meta Stored cluster-level igraph object, if available.
#' @param type Requested plot view.
#' @param main Optional plot title.
#' @param layout Optional two-column layout or igraph layout function.
#' @return Draws one graphics page as a side effect.
#' @noRd
.plot_cluster_overview <- function(graph,assigned,G,meta,type,main=NULL,layout=NULL) {
  atlas <- type!="matrix"
  matrix_view <- type!="atlas"
  directed <- igraph::is_directed(graph)
  if (atlas) xy <- .atlas_coordinates(graph,layout)
  if (matrix_view) rates <- .cluster_rates(graph,assigned,G,meta)

  margins <- graphics::par("mai")
  on.exit(graphics::par(mai=margins))
  graphics::par(mai=rep(0.08,4))
  graphics::plot.new()
  dims <- graphics::par("pin")
  w <- dims[1]
  h <- dims[2]
  graphics::plot.window(c(0,w),c(0,h),xaxs="i",yaxs="i")
  scale <- min(1.25,w/6,h/4)
  if (is.null(main)) main <- paste("Network clustering with",G,if (G==1) "cluster" else "clusters")
  graphics::text(0,h-0.15*scale,main,adj=c(0,0.5),font=2,cex=1.22*scale,col="#163449")
  subtitle <- sprintf("%s nodes  |  %s %s ties",format(length(assigned),big.mark=","),
                      format(igraph::ecount(graph),big.mark=","),
                      if (directed) "directed" else "undirected")
  graphics::text(0,h-0.40*scale,subtitle,adj=c(0,0.5),cex=0.81*scale,col="#445D6B")
  h <- h-0.62*scale
  aw <- mw <- w
  ah <- mh <- h
  ay <- mx <- 0
  if (atlas && matrix_view) {
    if (w>=h) {
      aw <- 0.55*w
      mx <- aw+0.12*scale
      mw <- w-mx
    } else {
      mh <- h*0.48
      ay <- mh+0.14*scale
      ah <- h-ay
    }
  }
  if (atlas) {
    graphics::text(0,ay+ah-0.09*scale,"Nodes in each cluster",adj=0,font=2,cex=0.98*scale)
    graphics::text(0,ay+ah-0.30*scale,"Blue highlights assigned nodes on the same layout.",
                   adj=0,cex=0.71*scale,col="#445D6B")
    .draw_cluster_atlas(graph,assigned,G,xy,0,ay,aw,ah-0.47*scale,scale)
  }
  if (matrix_view) {
    graphics::text(mx,mh-0.09*scale,"Tie probability (%)",adj=0,font=2,cex=0.98*scale)
    .draw_cluster_matrix(rates,directed,mx,0,mw,mh-0.27*scale,scale)
  }
}
