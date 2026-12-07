#' Fit a padded text rectangle inside a cluster symbol
#'
#' Smallest radius whose centred outline contains a padded text rectangle.
#' After scaling the rectangle to [-1,1]^2, the nearest boundary point in the
#' maximum norm is a vertex or an intersection of a side with a diagonal.
#'
#' @param outline Two-column matrix of unit polygon vertices in boundary order.
#' @param w Half-width of the padded label.
#' @param h Half-height of the padded label.
#' @return Radius needed to contain the rectangle, in the same units as its half-extents.
#' @noRd
.label_radius <- function(outline, w, h) {
  p <- sweep(outline,2,c(w,h),"/")
  q <- p[c(2:nrow(p),1L),,drop=FALSE]
  nearest <- min(pmax(abs(p[,1]),abs(p[,2])))
  for (sign in c(-1,1)) {
    a <- p[,1]-sign*p[,2]
    b <- q[,1]-sign*q[,2]
    crosses <- (a*b<0)
    t <- a[crosses]/(a[crosses]-b[crosses])
    x <- p[crosses,1]+t*(q[crosses,1]-p[crosses,1])
    nearest <- min(nearest,abs(x))
  }
  1/nearest
}

#' Measure the radius needed for each label on the current device
#'
#' Measure on the active device so glyph widths, line breaks and font sizes
#' correspond to the ink that igraph will actually draw.
#'
#' @param labels Text labels in node order.
#' @param shapes Registered igraph shape names.
#' @param cex Label expansion factors.
#' @param font Base graphics font codes.
#' @param family Font family names.
#' @param angle Label rotation angles in degrees.
#' @param n Number of nodes.
#' @return Numeric vector of physical radii in inches. Blank labels have radius zero.
#' @noRd
.label_inches <- function(labels, shapes, cex, font, family, angle, n) {
  radii <- numeric(n)
  labels <- rep_len(labels,n)
  keep <- which(!is.na(labels) & nzchar(as.character(labels)))
  if (!length(keep)) return(radii)
  styles <- data.frame(shape=rep_len(shapes,n)[keep],cex=rep_len(cex,n)[keep],
                       font=rep_len(font,n)[keep],family=rep_len(family,n)[keep],
                       angle=rep_len(angle,n)[keep])
  specs <- cbind(label=as.character(labels[keep]),styles)
  unique_rows <- !duplicated(specs)
  # match by integer group, avoiding repeated measurements of identical labels
  groups <- as.integer(interaction(specs,drop=TRUE,lex.order=TRUE))
  measured <- numeric(max(groups))
  for (j in which(unique_rows)) {
    st <- styles[j,]
    if (!is.finite(st$cex) || st$cex<=0) next
    txt <- labels[keep[j]]
    w <- graphics::strwidth(txt,"inches",cex=st$cex,font=st$font,family=st$family)
    h <- graphics::strheight(txt,"inches",cex=st$cex,font=st$font,family=st$family)
    a <- st$angle*pi/180
    half_w <- (abs(cos(a))*w+abs(sin(a))*h)/2+.035
    half_h <- (abs(sin(a))*w+abs(cos(a))*h)/2+.035
    i <- match(st$shape,.cluster_shapes,nomatch=1L)
    measured[groups[j]] <- .label_radius(.cluster_outlines[[i]],half_w,half_h)
  }
  radii[keep] <- measured[groups]
  radii
}

#' Enlarge igraph vertices to accommodate measured text
#'
#' @param params Resolved igraph plotting arguments.
#' @param n Number of nodes.
#' @return Vertex sizes in igraph units, respecting the device and plot frame.
#' @noRd
.label_sizes <- function(params, n) {
  p <- params
  radius <- .label_inches(p$vertex.label,p$vertex.shape,p$vertex.label.cex,
                          p$vertex.label.font,p$vertex.label.family,p$vertex.label.angle,n)
  base <- p$vertex.size
  if (!any(radius>0)) return(base)
  pin <- graphics::par("pin")
  # plot.window expands regular axes by four percent at each end.
  expand <- ifelse(c(graphics::par("xaxs"),graphics::par("yaxs"))=="r",1.08,1)
  if (isTRUE(p$add)) {
    usr <- graphics::par("usr")
    units <- max(diff(usr[1:2])/pin[1],diff(usr[3:4])/pin[2])
  } else {
    rescale <- !identical(p$rescale,FALSE)
    # Recover the coordinate span that the graphics device will use for one axis.
    span <- function(limits,axis) {
      if (length(limits)==2L) return(abs(diff(limits)))
      if (rescale || !is.matrix(p$layout)) return(2)
      diff(range(p$layout[,axis]))
    }
    ranges <- c(span(p$xlim,1),span(p$ylim,2))
    margin <- rep_len(if (is.null(p$margin)) 0 else p$margin,4L)
    if (rescale) ranges <- ranges+c(sum(margin[c(2,4)]),sum(margin[c(1,3)]))
    asp <- p$asp
    aspect <- if (length(asp)==1L && is.finite(asp) && asp>0) c(1,asp)/min(1,asp) else c(1,1)
    factor <- expand*aspect/pin
    units <- max(factor*(ranges+if (rescale) 2*max(base)/200 else 0))
    if (rescale) {
      # igraph pads both ends of a rescaled frame by the largest vertex radius.
      # Solve for the resulting scale directly, before converting inches.
      free <- 1-2*max(radius)*factor
      if (all(free>0)) units <- max(units,factor*ranges/free)
    }
  }
  pmax(base,200*units*radius)
}
