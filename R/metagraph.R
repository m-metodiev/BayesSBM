#' Set within-cluster connectivity to one for single-member clusters
#'
#' @param rates Square cluster-by-cluster matrix of tie fractions.
#' @param sizes Number of assigned vertices for each cluster in matrix order.
#' @return The connectivity matrix with singleton diagonal entries set to one.
#' @noRd
.singleton_diagonal <- function(rates, sizes) {
  singleton <- which(sizes == 1L)
  rates[cbind(singleton, singleton)] <- 1
  rates
}

#' Summarize observed edges under a fixed partition
#'
#' Complete-data maximum likelihood estimates at the selected membership allocation.
#'
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param G Number of fitted clusters.
#' @param membership Zero-based cluster assignment per fitted vertex.
#' @return Weighted igraph with one vertex per cluster and a connection_probability matrix.
#'   Singleton diagonals are one. Rates involving an empty cluster are missing.
#' @noRd
.metagraph <- function(net,G,membership) {
  blocks <- block_summary_cpp(.prepared_network(net),G,membership,net$directed)
  groups <- as.character(seq_len(G)-1L)
  proportion <- blocks$size/length(membership)
  style <- .group_style(G)
  size <- pmax(42,74*sqrt(proportion/max(proportion)))
  vertices <- list(name=groups,group_size=blocks$size,proportion=proportion,
                   label=style$label,color=style$color,shape=rep("circle",G),
                   size=size,size2=.68*size,frame.color=rep("#20242A",G),
                   label.color=rep("#172e39",G),label.family=rep("sans",G),label.font=rep(2,G))

  probability <- blocks$edges/blocks$possible
  probability[blocks$possible==0] <- NA_real_
  probability <- .singleton_diagonal(probability, blocks$size)
  dimnames(probability) <- list(groups,groups)
  present <- blocks$edges>0
  if (!net$directed) present[lower.tri(present)] <- FALSE
  ij <- which(present,arr.ind=TRUE)
  meta <- igraph::make_graph(as.vector(t(ij)),n=G,directed=net$directed)
  igraph::vertex_attr(meta) <- vertices
  weights <- unname(probability[ij])
  igraph::edge_attr(meta) <- list(edge_count=blocks$edges[ij],possible_pairs=blocks$possible[ij],
                                  weight=weights,width=6*weights)
  igraph::set_graph_attr(meta,"connection_probability",probability)
}
