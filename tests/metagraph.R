library(BayesSBM)

# Two pairs of vertices, one singleton and one empty MAP group.
z <- c(2L,2L,0L,0L,1L)
A <- matrix(0,5,5)
A[rbind(c(1,2),c(1,3),c(3,2),c(4,1),c(5,2))] <- 1
for (directed in c(TRUE,FALSE)) {
  X <- if (directed) A else pmax(A,t(A))
  m <- BayesSBM:::.metagraph(list(A=X,directed=directed),4L,z)
  v <- igraph::as_data_frame(m,what="vertices")
  e <- igraph::as_data_frame(m,what="edges")
  p <- igraph::graph_attr(m,"connection_probability")
  stopifnot(igraph::is_directed(m)==directed,identical(v$name,as.character(0:3)),
            identical(v$label,1:4),all(v$size>0),all(v$size2>0),
            identical(v$shape,rep("circle",4)),
            identical(v$color,BayesSBM:::.map_colors(4)),
            identical(v$group_size,c(2L,1L,2L,0L)),all(v$proportion==v$group_size/5),
            p["1","1"]==1,all(is.na(p["3",])),all(is.na(p[,"3"])),
            p["0","0"]==0,all(e$weight==p[cbind(e$from,e$to)]),
            all(e$weight==e$edge_count/e$possible_pairs),sum(e$edge_count)==5,
            p["2","2"]==if (directed) .5 else 1)
  if (directed) stopifnot(p["2","0"]==.25,p["0","2"]==.5,p["2","1"]==0)
  else stopifnot(p["2","0"]==.75,identical(p,t(p)))
}

# The public sampler uses the retained MAP partition with or without ECR.
g <- igraph::make_graph("Zachary")
for (align in c(TRUE,FALSE)) {
  f <- ClustSBM(g,3,iterations=15,burnin=5,relabel=align,estimate_evidence=FALSE)
  m <- f$metagraph
  stopifnot(igraph::is_igraph(m),
            identical(igraph::vertex_attr(m,"group_size"),tabulate(f$membership+1L,3L)),
            sum(igraph::edge_attr(m,"edge_count"))==igraph::ecount(g))
}

single <- ClustSBM(matrix(0,1,1),1,iterations=1, burnin=0)
stopifnot(igraph::vcount(single$metagraph)==1,igraph::ecount(single$metagraph)==0,
          igraph::graph_attr(single$metagraph,"connection_probability")[1,1]==1)

# Each of the first twenty labels has a registered outline. Verify clipping
# against the horizontal side intersections of a diamond with unequal sizes.
styles <- BayesSBM:::.group_style(21)
stopifnot(!anyDuplicated(styles$shape[1:20]), styles$shape[21]==styles$shape[1],
          all(styles$shape %in% igraph::shapes()))
coords <- matrix(c(0,0,5,0, 0,0,0,5),nrow=2,byrow=TRUE)
edges <- matrix(c(1,2,1,2),2,byrow=TRUE)
clip <- igraph::shapes("BayesSBM_diamond")$clip
ends <- clip(coords,edges,function(...) c(1,2))
expected <- matrix(c(1,0,3,0, 0,1,0,3),2,byrow=TRUE)
stopifnot(max(abs(ends-expected))<1e-12,
          identical(ends[,1:2],clip(coords,edges,function(...) c(1,2),"from")))

# Exercise all network shapes and numbered metagraph circles, including bare igraph plotting.
ring <- igraph::make_ring(20, directed=TRUE)
z <- 0:19
net <- list(A=igraph::as_adjacency_matrix(ring,sparse=FALSE),directed=TRUE)
meta <- BayesSBM:::.metagraph(net,20L,z)
fit <- structure(list(graph=ring,membership=z,metagraph=meta),class="BayesSBM_fit")
stopifnot(identical(igraph::vertex_attr(meta,"shape"),rep("circle",20)),
          identical(igraph::vertex_attr(meta,"label"),1:20))
grDevices::pdf(NULL)
plot(fit,layout=igraph::layout_in_circle(ring))
stopifnot(identical(plot_metagraph(fit),fit),
          identical(plot_metagraph(fit$metagraph),meta))
plot(meta)
grDevices::dev.off()

# Each exported function draws exactly one panel, leaving the other half of a
# user-supplied layout for the next call. The text identifies which view drew.
file <- tempfile(fileext=".ps")
grDevices::postscript(file,horizontal=FALSE,useKerning=FALSE)
graphics::par(mfrow=c(1,2))
margins <- graphics::par("mai")
graph_view <- withVisible(plot_metagraph(fit,vertex.label="GraphMarker"))
stopifnot(identical(graphics::par("mfg")[1:2],c(1L,1L)))
# Earlier saved metagraphs stored NA on every singleton diagonal.
old_rates <- igraph::graph_attr(meta,"connection_probability")
diag(old_rates) <- NA_real_
old_meta <- igraph::set_graph_attr(meta,"connection_probability",old_rates)
matrix_view <- withVisible(plot_connectivity_matrix(old_meta,main="MatrixMarker"))
stopifnot(identical(graphics::par("mfg")[1:2],c(1L,2L)),
          identical(graph_view$value,fit),!graph_view$visible,
          identical(matrix_view$value,old_meta),!matrix_view$visible,
          isTRUE(all.equal(graphics::par("mai"),margins)))
grDevices::dev.off()
output <- readLines(file,warn=FALSE)
unlink(file)
matrix_title <- grep("Tie probability",output,fixed=TRUE)
stopifnot(!any(grepl("(N/A)",output,fixed=TRUE)),length(matrix_title)==1L,any(grepl("GraphMarker",output,fixed=TRUE)),
          any(grepl("MatrixMarker",output,fixed=TRUE)),
          any(grepl("Nodes",output,fixed=TRUE)),any(grepl("Receiving cluster",output,fixed=TRUE)))

# Automatic plots preserve the RNG, while graph-supplied and explicit
# coordinates bypass automatic spacing. A collection uses this same method.
grDevices::pdf(NULL, width=6, height=4)
set.seed(803)
rng <- .Random.seed
style <- BayesSBM:::.network_plot_layout(ring,list(),14)
stopifnot(identical(style,BayesSBM:::.network_plot_layout(ring,list(),14)),
          identical(rng,.Random.seed), diff(style$xlim)>diff(style$ylim))
given <- igraph::layout_in_circle(ring)
positioned <- igraph::set_graph_attr(ring,"layout",given)
stopifnot(identical(BayesSBM:::.network_plot_layout(positioned,list(),14)$layout,given),
          identical(BayesSBM:::.network_plot_layout(ring,list(layout=given),14),list()))
margins <- graphics::par("mai")
stopifnot(identical(plot(fit),fit), identical(rng,.Random.seed),
          isTRUE(all.equal(margins,graphics::par("mai"))))
plot(single)
grDevices::dev.off()

# Font metrics distinguish equally long labels; unlabelled vertices keep their
# original size. Narrow arms on a star require extra space for the same text.
grDevices::pdf(NULL, width=6, height=4)
lab <- BayesSBM:::.label_inches(c("WWWW","iiii","WWWW",NA,"","one\ntwo"),
                                 c("circle","circle",styles$shape[6],rep("circle",3)),
                                 1,1,"sans",0,6)
stopifnot(lab[1]>lab[2],lab[3]>lab[1],all(lab[4:5]==0),lab[6]>0)
# A rectangle in a square requires the larger half-extent as its radius.
stopifnot(abs(BayesSBM:::.label_radius(BayesSBM:::.cluster_outlines$square,.4,.1)-.4)<1e-12)
# Check the top corner of a circle, including uncertainty from its polygon approximation.
circle <- BayesSBM:::.label_radius(BayesSBM:::.cluster_outlines$circle,.4,.12)
stopifnot(abs(circle-sqrt(.4^2+.12^2))<.001)
plot(fit, vertex.label=c("Wide WWWW","Thin iiii",rep(NA_character_,18)))
grDevices::dev.off()
