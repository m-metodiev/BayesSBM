library(BayesSBM)

# Scanning still validates entries after the first asymmetric edge.
for (type in c("double","integer","logical")) {
  A <- matrix(0,19L,19L)
  A[2,1] <- 1
  storage.mode(A) <- type
  stopifnot(BayesSBM:::.network(A)$directed)
  A[1,2] <- A[2,1]
  stopifnot(!BayesSBM:::.network(A)$directed)
  A[1,2] <- 0L
  storage.mode(A) <- type
  A[18,19] <- NA
  stopifnot(inherits(try(BayesSBM:::.network(A),silent=TRUE),"try-error"))
}

# Exercise a partial 64-vertex tile and word. The graph is shared between
# chains, but a new partition must give a new set of exact block counts.
for (directed in c(FALSE,TRUE)) {
  n <- 513L
  set.seed(193)
  A <- matrix(as.integer(runif(n*n)<.4),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  stopifnot(identical(BayesSBM:::adjacency_directed_cpp(A),directed))
  graph <- BayesSBM:::prepare_network_cpp(A,directed)
  start <- rep_len(0:3,n)
  invisible(BayesSBM:::gibbs_cpp(graph,4L,2L,start,rep(1,4),1,directed))
  for (z in list(start,rev(start),integer(n),sample.int(3,n,replace=TRUE)-1L)) {
    indicators <- outer(z,0:3,"==")*1
    expected <- crossprod(indicators,A %*% indicators)
    if (!directed) diag(expected) <- diag(expected)/2
    measured <- BayesSBM:::block_summary_cpp(graph,4L,z,directed)
    stopifnot(identical(expected,measured$edges),all(colSums(indicators)==measured$size))
  }
  A[n,1] <- NA_integer_
  stopifnot(inherits(try(BayesSBM:::adjacency_directed_cpp(A),silent=TRUE),"try-error"),
            inherits(try(BayesSBM:::prepare_network_cpp(A,directed),silent=TRUE),"try-error"))
}

# A dominant cluster can contain nearly all vertices. Check internal and
# crossing edges independently, including reciprocal arcs and stored gaps.
for (directed in c(FALSE,TRUE)) {
  n <- 321L
  set.seed(193)
  A <- matrix(as.integer(runif(n*n)<.012),n)
  A[2:4,2:4] <- 1L
  A[2,15] <- A[17,3] <- 1L
  if (!directed) A <- pmax(A,t(A))
  diag(A) <- 0L
  for (m in list(A,1L-A)) {
    diag(m) <- 0L
    graph <- BayesSBM:::prepare_network_cpp(m,directed)
    z <- rep(2L,n)
    z[1:4] <- c(0L,0L,1L,3L)
    for (labels in list(z,rev(z),rep(1L,n))) {
      Z <- outer(labels,0:3,"==")*1
      expected <- crossprod(Z,m %*% Z)
      if (!directed) diag(expected) <- diag(expected)/2
      stats <- BayesSBM:::block_summary_cpp(graph,4L,labels,directed)
      stopifnot(identical(expected,stats$edges),all(colSums(Z)==stats$size))
    }
    one <- BayesSBM:::block_summary_cpp(graph,1L,integer(n),directed)
    stopifnot(one$size==n,one$edges==sum(m)/(if (directed) 1 else 2))
  }
}

# A -> B, B -> A and B -> C. With one cluster the integrated log evidence
# is log B(4,4) under a uniform beta prior (3 observed arcs of 6 possible).
A <- matrix(c(0,1,0, 1,0,1, 0,0,0),3,byrow=TRUE,
            dimnames=list(LETTERS[1:3],LETTERS[1:3]))
arc_graph <- igraph::graph_from_adjacency_matrix(A,mode="directed")
for (kernel in c("collapsed","uncollapsed")) {
  ref <- ClustSBM(arc_graph,G=1:2,iterations=100,burnin=10,sampler=kernel,seed=19)
  for (input in list(A,igraph::as_adjacency_matrix(arc_graph,sparse=TRUE))) {
    fit <- ClustSBM(input,G=1:2,iterations=100,burnin=10,sampler=kernel,seed=19)
    for (i in seq_along(fit)) {
      f <- fit[[i]]
      stopifnot(igraph::is_directed(f$graph),igraph::is_directed(f$metagraph),
                identical(igraph::as_adjacency_matrix(f$graph,sparse=FALSE),A),
                identical(f$clusterList,ref[[i]]$clusterList),
                identical(f$lps,ref[[i]]$lps),identical(f$parameters,ref[[i]]$parameters),
                is.finite(f$log_marginal_likelihood),
                identical(f$log_marginal_likelihood,ref[[i]]$log_marginal_likelihood))
    }
    stopifnot(abs(fit[[1]]$log_marginal_likelihood-lbeta(4,4))<1e-10)
  }
}

# Reciprocal arcs and undirected edges have the same adjacency matrix but
# different numbers of possible dyads. Respect the igraph direction flag.
S <- pmax(A,t(A))
undirected <- ClustSBM(S,G=1,iterations=1,burnin=0)
reciprocal <- ClustSBM(igraph::graph_from_adjacency_matrix(S,mode="directed"),
                       G=1,iterations=1,burnin=0)
stopifnot(!igraph::is_directed(undirected$graph),igraph::is_directed(reciprocal$graph),
          abs(undirected$log_marginal_likelihood-lbeta(3,2))<1e-10,
          abs(reciprocal$log_marginal_likelihood-lbeta(5,3))<1e-10)

# Sparse representations, explicit zeros and isolated vertices must preserve
# both the edge order of the returned graph and the entire Gibbs trajectory.
sp <- Matrix::sparseMatrix(i=c(1,2,3,4),j=c(4,4,1,3),x=c(1,1,0,1),
                           dims=c(6,6),dimnames=list(letters[1:6],LETTERS[1:6]))
sym <- Matrix::forceSymmetric(sp,uplo="U")
for (m in list(sp,methods::as(sp,"RsparseMatrix"),methods::as(sp,"TsparseMatrix"),
               sym,methods::as(sym,"nMatrix"),methods::as(sp,"lMatrix"),
               Matrix::sparseMatrix(i=integer(),j=integer(),dims=c(6,6)))) {
  dense <- as.matrix(m)
  reference <- ClustSBM(dense,G=3,iterations=25,burnin=8,seed=140,init="RANDOM",
                        sampler="uncollapsed",estimate_evidence=FALSE)
  rng <- .Random.seed
  fit <- ClustSBM(m,G=3,iterations=25,burnin=8,seed=140,init="RANDOM",
                  sampler="uncollapsed",estimate_evidence=FALSE)
  fields <- c("clusterList","lps","membership","membership_matrix","parameters")
  stopifnot(identical(rng,.Random.seed),identical(fit[fields],reference[fields]),
            identical(igraph::as_edgelist(fit$graph),igraph::as_edgelist(reference$graph)),
            identical(igraph::vertex_attr(fit$graph),igraph::vertex_attr(reference$graph)),
            igraph::vcount(fit$graph)==6, inherits(BayesSBM:::.network(m)$A,"dgCMatrix"))
}
for (value in c(NA_real_,NaN,Inf,-1,0.5)) {
  bad <- sp
  bad[1,2] <- value
  stopifnot(inherits(try(BayesSBM:::.network(bad),silent=TRUE),"try-error"))
}
sp[2,2] <- 1
stopifnot(inherits(try(BayesSBM:::.network(sp),silent=TRUE),"try-error"))

g <- igraph::as_directed(igraph::make_ring(140),mode="mutual")
net <- BayesSBM:::.network(g)
stopifnot(net$directed,inherits(net$A,"dgCMatrix"))
for (init in c("AUTO","KMEANS","HCLUST","RANDOM")) {
  start <- function(x) {
    set.seed(87)
    list(BayesSBM:::.initial(x,4,init,2,both=TRUE),.Random.seed)
  }
  stopifnot(identical(start(net$A),start(as.matrix(net$A))))
}

# The shared graph can store missing dyads. Check both repeated allocations
# and individual changes (including a vertex incident to no missing dyad).
for (directed in c(FALSE,TRUE)) {
  n <- 128L
  A <- matrix(1L,n,n)
  diag(A) <- 0L
  A[2,5] <- 0L
  if (!directed) A[5,2] <- 0L
  z <- rep_len(0:2,n)
  labels <- matrix(z,5,n,byrow=TRUE)
  labels[2:5,1] <- 2L
  labels[4:5,5] <- 0L
  labels[5,2] <- 2L
  for (input in list(A,A==1L,Matrix::Matrix(A,sparse=TRUE))) {
    if (inherits(input,"sparseMatrix"))
      input <- methods::as(input,"generalMatrix")
    ptr <- BayesSBM:::prepare_network_cpp(input,directed)
    score <- function(graph) BayesSBM:::log_posterior_cpp(graph,3L,labels,c(.4,1,2),.73,directed)
    summary_at <- function(graph) BayesSBM:::block_summary_cpp(graph,3L,z,directed)
    stopifnot(identical(score(ptr),score(A)),identical(summary_at(ptr),summary_at(A)))
    BayesSBM:::release_network_cpp(ptr)
    stopifnot(inherits(try(score(ptr),silent=TRUE),"try-error"))
  }
}

# Equal incoming and outgoing degrees alone cannot establish symmetry.
# The same edge order must also survive storage of the complementary graph.
n <- 129L
cycle <- matrix(0L,n,n)
cycle[cbind(seq_len(n),seq_len(n)%%n+1L)] <- 1L
for (A in list(cycle,pmax(cycle,t(cycle)),1L-cycle,1L-pmax(cycle,t(cycle)),cycle*0L)) {
  diag(A) <- 0L
  dimnames(A) <- list(paste0("from",seq_len(n)),paste0("to",seq_len(n)))
  ij <- which(A==1L,arr.ind=TRUE)
  # A stored zero on the diagonal is a valid absent edge.
  X <- Matrix::sparseMatrix(i=c(ij[,1],1L),j=c(ij[,2],1L),x=c(rep(1,nrow(ij)),0),
                            dims=dim(A),dimnames=dimnames(A))
  net <- BayesSBM:::.network(X,prepare=TRUE)
  directed <- any(A!=t(A))
  order_by_source <- which(t(A)!=0L,arr.ind=TRUE)
  if (!directed) order_by_source <- order_by_source[order_by_source[,2]<order_by_source[,1],,drop=FALSE]
  expected <- as.integer(t(order_by_source[,2:1,drop=FALSE]))
  p <- BayesSBM:::.prepared_network(net)
  stopifnot(identical(net$directed,directed),all(net$A@x==1),
            identical(BayesSBM:::network_endpoints_cpp(p),expected),
            identical(dimnames(net$A),dimnames(A)))
  BayesSBM:::release_network_cpp(p)
  stopifnot(inherits(try(BayesSBM:::network_endpoints_cpp(p),silent=TRUE),"try-error"))
}
