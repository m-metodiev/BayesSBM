# Unit outlines are shared by the igraph vertices, clipping and legend.
.cluster_outlines <- local({
  # Generate evenly spaced vertices, allowing alternating radii for stars.
  regular <- function(n, angle=pi/2, radius=1) {
    theta <- angle + (seq_len(n)-1L)*2*pi/n
    cbind(radius*cos(theta), radius*sin(theta))
  }
  # Pair consecutive x and y values in boundary order.
  polygon <- function(...) matrix(c(...), ncol=2L, byrow=TRUE)
  cross <- polygon(-.36,1, .36,1, .36,.36, 1,.36, 1,-.36, .36,-.36,
                   .36,-1, -.36,-1, -.36,-.36, -1,-.36, -1,.36, -.36,.36)
  bow <- polygon(-1,.85, 0,.32, 1,.85, 1,-.85, 0,-.32, -1,-.85)
  list(circle=regular(64), square=polygon(-1,-1, 1,-1, 1,1, -1,1),
       triangle=regular(3, radius=1.15), diamond=regular(4), cross=cross,
       star=regular(10, radius=c(1.15,.51)), hexagon=regular(6,0),
       inverted_triangle=regular(3,-pi/2,1.15),
       bar=polygon(-1,.52, 1,.52, 1,-.52, -1,-.52), pentagon=regular(5),
       saltire=cross %*% matrix(c(1,1,-1,1)/sqrt(2),2),
       trapezoid=polygon(-.56,.75, .56,.75, 1,-.75, -1,-.75),
       left_triangle=regular(3,pi,1.15), right_triangle=regular(3,0,1.15),
       shield=polygon(-.84,.83, .84,.83, .84,-.24, 0,-1.12, -.84,-.24),
       bow_tie=bow, hourglass=bow[,2:1], oval=sweep(regular(48),2,c(.62,1.1),"*"),
       parallelogram=polygon(-.59,.76, 1.12,.76, .59,-.76, -1.12,-.76),
       four_point_star=regular(8, radius=c(1.15,.45)))
})

.cluster_shapes <- names(.cluster_outlines)
.cluster_shapes[-(1:2)] <- paste0("BayesSBM_", .cluster_shapes[-(1:2)])

#' Create igraph drawing and clipping callbacks for a cluster outline
#'
#' @param outline Two-column matrix of unit polygon vertices in boundary order.
#' @return List containing the plot and clip functions accepted by igraph.
#' @noRd
.polygon_shape <- function(outline) {
  force(outline)
  side <- outline[c(2:nrow(outline),1L),,drop=FALSE] - outline
  area <- outline[,1]*side[,2] - outline[,2]*side[,1]
  # Draw the unit outline at each displayed vertex using its own size and colors.
  plot <- function(coords, v=NULL, params) {
    # Resolve igraph vertex attributes for the requested vertex subset.
    value <- function(name) {
      x <- params("vertex",name)
      if (length(x)>1L && !is.null(v)) x <- x[v]
      rep_len(x,nrow(coords))
    }
    sizes <- value("size")
    fills <- value("color")
    frames <- value("frame.color")
    widths <- value("frame.width")
    for (i in seq_len(nrow(coords))) {
      graphics::polygon(coords[i,1]+sizes[i]*outline[,1],
                        coords[i,2]+sizes[i]*outline[,2], col=fills[i],
                        border=if (widths[i]>0) frames[i] else NA, lwd=max(1,widths[i]))
    }
  }
  # Shorten one or both ends of each edge to meet the polygon boundary.
  clip <- function(coords, el, params, end=c("both","from","to")) {
    end <- match.arg(end)
    sizes <- params("vertex","size")
    # Intersect the ray from each endpoint with the sides of its unit outline.
    endpoint <- function(columns, other, nodes) {
      center <- coords[,columns,drop=FALSE]
      delta <- coords[,other,drop=FALSE]-center
      size <- if (length(sizes)==1L) rep(sizes,nrow(coords)) else sizes[nodes]
      for (i in seq_len(nrow(coords))) {
        dx <- delta[i,1]
        dy <- delta[i,2]
        if (dx==0 && dy==0) next
        denom <- dx*side[,2]-dy*side[,1]
        along <- (outline[,1]*dy-outline[,2]*dx)/denom
        distance <- area/denom
        hit <- is.finite(along) & along >= -1e-10 & along <= 1+1e-10 & distance>0
        center[i,] <- center[i,]+delta[i,]*size[i]*min(distance[hit])
      }
      center
    }
    if (end=="from") return(endpoint(1:2,3:4,el[,1]))
    if (end=="to") return(endpoint(3:4,1:2,el[,2]))
    cbind(endpoint(1:2,3:4,el[,1]),endpoint(3:4,1:2,el[,2]))
  }
  list(plot=plot,clip=clip)
}

#' Register cluster glyphs when the namespace loads
#'
#' @param libname Library directory passed by the R namespace loader.
#' @param pkgname Package name passed by the R namespace loader.
#' @return Registers the package's polygon shapes with igraph as a side effect.
#' @noRd
.onLoad <- function(libname, pkgname) {
  for (i in 3:length(.cluster_shapes)) {
    shape <- .polygon_shape(.cluster_outlines[[i]])
    igraph::add_shape(.cluster_shapes[i], plot=shape$plot, clip=shape$clip)
  }
}
