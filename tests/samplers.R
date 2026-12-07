library(BayesSBM)

# A one-cluster sweep still draws once per vertex, including during burn-in.
for (directed in c(FALSE, TRUE)) {
  A <- igraph::as_adjacency_matrix(igraph::make_ring(9, directed=directed), sparse=FALSE)
  set.seed(319)
  f <- BayesSBM:::gibbs_cpp(A, 1L, 7L, integer(9), .4, .7, directed, 3L)
  rng <- .Random.seed
  set.seed(319)
  invisible(runif(9L * (7L + 3L)))
  possible <- if (directed) 72 else 36
  expected <- lbeta(.7 + 9, .7 + possible - 9) - lbeta(.7,.7)
  stopifnot(identical(rng,.Random.seed), all(f$occupied == 1L), f$empty == 0L,
            all(vapply(f$clusterList, function(z) all(z == 0L), logical(1))),
            all(abs(f$lps - expected) < 1e-12))
}

# Three cliques give long runs in one partition and occasional departures.
# Restarting every sweep forces the reference path to recompute the conditionals.
for (directed in c(FALSE, TRUE)) {
  start <- rep(0:2, 6)
  A <- 1 * outer(start, start, "==")
  diag(A) <- 0
  a <- if (directed) 80 else 20
  run <- function(z, draws) BayesSBM:::gibbs_cpp(A, 3L, draws, z, rep(1,3), a, directed)
  set.seed(87)
  full <- run(start, 192L)
  rng <- .Random.seed
  set.seed(87)
  z <- start
  for (j in seq_along(full$lps)) {
    step <- run(z, 1L)
    stopifnot(identical(step$clusterList[[1L]], full$clusterList[[j]]),
              identical(step$lps[1L], full$lps[j]))
    z <- as.integer(step$clusterList[[1L]])
  }
  stopifnot(identical(.Random.seed,rng),
            any(vapply(full$clusterList, function(x) any(as.integer(x) != start), logical(1))))
}

# The uncollapsed sampler can reuse bounds across quiet sweeps. Restarting at
# each sweep forces a fresh calculation with exactly the same random inputs.
for (directed in c(FALSE, TRUE)) {
  G <- 6L
  z0 <- rep(0:(G-1L), 32L)
  set.seed(140)
  p <- matrix(.01, G, G)
  p[cbind(seq_len(G), c(2L,1L,4L,3L,6L,5L))] <- .55
  A <- matrix(as.integer(runif(length(z0)^2) < p[z0+1L,z0+1L]), length(z0))
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  sweep <- function(z, draws) BayesSBM:::gibbs_cpp(A, G, draws, z, rep(1,G), 1,
      directed, collapsed=FALSE, keep_parameters=FALSE)
  set.seed(217)
  chain <- sweep(z0, 40L)
  rng <- .Random.seed
  set.seed(217)
  z <- z0
  for (j in seq_along(chain$lps)) {
    step <- sweep(z, 1L)
    stopifnot(identical(step$clusterList[[1L]],chain$clusterList[[j]]),
              identical(step$lps,chain$lps[j]), identical(step$occupied,chain$occupied[j]))
    z <- as.integer(step$clusterList[[1L]])
  }
  stopifnot(identical(.Random.seed,rng))
}

# Many isolates exercise the uncollapsed odds bound before the neighbor cache.
# Restarting at each sweep disables the partition bound. The same seed should
# reproduce every move, including departures from the single occupied cluster.
for (directed in c(FALSE, TRUE)) {
  n <- 180L
  G <- 4L
  set.seed(193)
  A <- matrix(as.integer(runif(n*n)<.8/n),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  network <- BayesSBM:::prepare_network_cpp(A,directed)
  sweep <- function(z, draws) BayesSBM:::gibbs_cpp(network,G,draws,z,rep(.4,G),1,
                                                    directed,collapsed=FALSE,keep_parameters=FALSE)
  set.seed(217)
  chain <- sweep(integer(n),160L)
  rng <- .Random.seed
  set.seed(217)
  z <- integer(n)
  for (j in seq_along(chain$lps)) {
    step <- sweep(z,1L)
    stopifnot(identical(step$clusterList[[1L]],chain$clusterList[[j]]),
              identical(step$lps,chain$lps[j]),identical(step$occupied,chain$occupied[j]))
    z <- as.integer(step$clusterList[[1L]])
  }
  stopifnot(identical(rng,.Random.seed), any(chain$occupied==1L))
}

# Independent full enumeration of each one-site conditional using all dyads.
check_sweeps <- function(graph, start, sweeps, alpha=c(.4, 1.2, 2.3)) {
  A <- igraph::as_adjacency_matrix(graph, sparse = FALSE)
  directed <- igraph::is_directed(graph)
  dyads <- which(if (directed) row(A) != col(A) else upper.tri(A), arr.ind = TRUE)
  edges <- as.logical(A[dyads])
  G <- length(alpha)
  a <- .7
  joint <- function(z) {
    g <- z[dyads[, 1]]
    h <- z[dyads[, 2]]
    block <- 1L + if (directed) g + G*h else pmin(g,h) + G*pmax(g,h)
    yes <- tabulate(block[edges], G*G)
    no <- tabulate(block[!edges], G*G)
    lgamma(sum(alpha)) - lgamma(sum(alpha) + length(z)) +
      sum(lgamma(alpha + tabulate(z + 1L, G)) - lgamma(alpha)) +
      sum(lbeta(a + yes, a + no) - lbeta(a, a))
  }
  fit <- ClustSBM(graph, G, init = list(start), seed = 2851, iterations = sweeps,
                  burnin = 0, n_dirichlet = alpha, a0 = a,
                  sampler = "collapsed", relabel = FALSE, estimate_evidence = FALSE)
  stopifnot(identical(fit$sampler, "collapsed"), is.null(fit$parameters))
  set.seed(2851)
  z <- start
  for (s in seq_len(sweeps)) {
    for (i in seq_along(z)) {
      lp <- vapply(0:(G-1L), function(k) joint(replace(z,i,k)), numeric(1))
      w <- exp(lp - max(lp))
      z[i] <- which(cumsum(w) > runif(1)*sum(w))[1] - 1L
    }
    stopifnot(identical(z, as.integer(fit$clusterList[[s]])),
              abs(fit$lps[s] - joint(z)) < 1e-9)
  }
}

arcs <- matrix(c(1,2, 2,1, 2,3, 4,2, 5,3, 5,1), ncol = 2, byrow = TRUE)

# Rebuild every candidate's full joint density independently of the collapsed
# conditional. Exercise empty labels with repeated and distinct prior shapes,
# and on both sides of the 64-label limit for the column cache.
for (directed in c(FALSE, TRUE)) for (G in c(16L, 65L)) {
  n <- 129L
  set.seed(193)
  A <- matrix(as.integer(runif(n*n) < 4/n), n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  graph <- BayesSBM:::prepare_network_cpp(A, directed)
  z <- rep_len(c(0L, 3L, G-1L), n)
  alpha <- if (G == 16L) rep_len(c(.25, .6, 1.3), G) else seq_len(G)/G
  set.seed(217)
  chain <- BayesSBM:::gibbs_cpp(graph, G, 3L, z, alpha, .7, directed)
  rng <- .Random.seed
  set.seed(217)
  for (draw in chain$clusterList) {
    for (i in seq_along(z)) {
      candidates <- matrix(z, G, n, byrow=TRUE)
      candidates[,i] <- seq_len(G)-1L
      lp <- BayesSBM:::log_posterior_cpp(graph, G, candidates, alpha, .7, directed)
      weights <- exp(lp-max(lp))
      z[i] <- which(cumsum(weights) > runif(1)*sum(weights))[1L]-1L
    }
    stopifnot(identical(z, as.integer(draw)))
  }
  stopifnot(identical(rng, .Random.seed))
}

# Restarting the collapsed kernel from its final allocation and RNG state
# continues the same chain. Short segments bypass the hashed table, giving
# a reference even for the 64th vertex and the high bit of an eight-way label.
for (directed in c(FALSE,TRUE)) for (G in c(2L,5L,8L)) {
  n <- 64L
  start <- rep_len(seq_len(G)-1L,n)
  set.seed(81)
  A <- matrix(rbinom(n*n,1,ifelse(outer(start,start,"=="),.65,.03)),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  run <- function(z,draws) BayesSBM:::gibbs_cpp(A,G,draws,z,seq_len(G)/3,.7,directed)
  set.seed(546)
  full <- run(start,160L)
  rng <- .Random.seed
  set.seed(546)
  z <- start
  for (j in 0:7) {
    piece <- run(z,20L)
    rows <- j*20L+seq_len(20L)
    stopifnot(identical(piece$clusterList,full$clusterList[rows]),
              identical(piece$lps,full$lps[rows]))
    z <- as.integer(piece$clusterList[[20L]])
  }
  stopifnot(identical(.Random.seed,rng))
}

# The middle vertex can switch clusters after several move-free sweeps.
# Check its draw and every subsequent site against independent joint masses.
for (directed in c(FALSE,TRUE)) {
  start <- rep(0:2,each=5)
  A <- outer(start,start,"==")*1L
  A[7,] <- A[,7] <- 0L
  A[7,c(1:2,11:12)] <- 1L
  if (directed) A[c(3:4,13:14),7] <- 1L else A[,7] <- A[7,]
  diag(A) <- 0L
  g <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
  check_sweeps(g,start,50L)
}

gd <- igraph::graph_from_edgelist(arcs, directed = TRUE)
gu <- igraph::as_undirected(gd, mode = "collapse")
for (g in list(gu, gd)) {
  check_sweeps(g, c(0L,0L,1L,1L,0L), 20L)
  # Revisiting the same two-cluster conditional still consumes one uniform.
  # Start with an empty cluster and keep the label-specific priors unequal.
  check_sweeps(g, integer(5), 64L, alpha=c(.6, 1.8))
  # Conditional parameter draws align with the returned allocation and ECR.
  args <- list(Y=g, G=2L, iterations=4000, burnin=100,
               seed=82, estimate_evidence=FALSE)
  raw <- do.call(ClustSBM, c(args, list(relabel=FALSE)))
  aligned <- do.call(ClustSBM,args)
  explicit <- do.call(ClustSBM,c(args,list(sampler="uncollapsed")))
  fields <- c("sampler","clusterList","lps","parameters")
  stopifnot(identical(aligned$sampler,"uncollapsed"),identical(aligned[fields],explicit[fields]))
  z <- do.call(rbind,raw$clusterList)
  mapped <- do.call(rbind,aligned$clusterList)
  flip <- z[,1] != mapped[,1]
  P <- raw$parameters$proportions
  B <- raw$parameters$edge_probabilities
  stopifnot(any(flip), any(!flip), identical(dim(B),c(2L,2L,4000L)),
            identical(dim(P),c(4000L,2L)), max(abs(rowSums(P)-1)) < 1e-14,
            all(B >= 0 & B <= 1), all(P >= 0 & P <= 1))
  for (swapped in c(FALSE, TRUE)) {
    s <- which(flip == swapped)
    idx <- if (swapped) 2:1 else 1:2
    stopifnot(identical(P[s,idx], aligned$parameters$proportions[s,]),
              identical(B[idx,idx,s], aligned$parameters$edge_probabilities[,,s]))
  }

  size <- rowSums(z == 0L)
  # Conditional on allocations with at least three members of cluster zero.
  keep <- size >= 3L
  stopifnot(sum(keep) > 500L, abs(mean((P[,1] - (1+size)/7)[keep])) < .025)
  A <- igraph::as_adjacency_matrix(g,sparse=FALSE)
  directed <- igraph::is_directed(g)
  dyads <- which(if (directed) row(A) != col(A) else upper.tri(A), arr.ind=TRUE)
  tail <- z[,dyads[,1]]
  head <- z[,dyads[,2]]
  cross <- if (directed) tail==0 & head==1 else tail!=head
  hits <- rowSums(cross[,as.logical(A[dyads]),drop=FALSE])
  total <- rowSums(cross)
  mean12 <- (1+hits)/(2+total)
  keep <- mean12 > .5
  stopifnot(sum(keep)>100, abs(mean((B[1,2,] - mean12)[keep])) < .035)
  stopifnot(identical(B[1,2,],B[2,1,]) == !directed)
}

# The first update exceeds the cache limit, exercising direct log prediction.
check_sweeps(igraph::make_ring(35, directed=FALSE), integer(35), 2L)
check_sweeps(igraph::make_ring(35, directed=TRUE), integer(35), 2L)

# Compare cached large-block predictions with full joint masses while initially
# empty labels have both equal and unequal Dirichlet shapes.
for (directed in c(FALSE, TRUE))
  check_sweeps(igraph::make_ring(45, directed=directed), integer(45), 4L,
               alpha=c(.4, 1.2, 1.2, 2.3))

# At 24 clusters both graph types reuse cache slots across different block
# pairs. Check each update against the independently enumerated conditional.
for (directed in c(FALSE, TRUE))
  check_sweeps(igraph::make_ring(30, directed=directed), (0:29) %% 24L, 2L,
               alpha=rep(c(.5, 1), 12))

# Exercise reuse and invalidation on a graph large enough to cache predictions
# for unchanged blocks, and check incremental edge counts after uncollapsed moves.
for (directed in c(FALSE, TRUE)) {
  set.seed(561)
  g <- igraph::sample_gnp(64, .1, directed=directed)
  start <- rep(0:3,16)
  check_sweeps(g, start, 3L, alpha=rep(.7,4))
  f <- ClustSBM(g, G=4, sampler="uncollapsed", init=list(start), iterations=64,
                burnin=4, seed=561, relabel=FALSE, estimate_evidence=FALSE)
  A <- igraph::as_adjacency_matrix(g,sparse=FALSE)
  observed <- BayesSBM:::log_posterior_cpp(A,4L,do.call(rbind,f$clusterList),rep(1,4),1,directed)
  stopifnot(identical(observed,f$lps))
}

# Two stable cores and four weakly attached vertices exercise the neighbor
# table while individual vertices can still move between clusters.
for (directed in c(FALSE, TRUE)) {
  start <- rep(0:1, each=32L)
  p <- ifelse(outer(start,start,"=="), .7, .25)
  movable <- c(31L,32L,63L,64L)
  p[movable,] <- p[,movable] <- .475
  set.seed(102)
  A <- matrix(rbinom(64^2,1,p),64)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  g <- igraph::graph_from_adjacency_matrix(A, mode=if (directed) "directed" else "undirected")
  check_sweeps(g, start, 8L, alpha=c(1,1))
  f <- ClustSBM(g, G=2, sampler="uncollapsed", init=list(start), iterations=64,
                burnin=4, seed=561, relabel=FALSE, estimate_evidence=FALSE)
  z <- do.call(rbind,f$clusterList)
  stopifnot(any(diff(z[,movable])!=0),
            identical(f$lps, BayesSBM:::log_posterior_cpp(A,2L,z,c(1,1),1,directed)))
}

# On a large graph the long chain promotes repeated log-gamma lookups to
# a dense table. Restarting frequently gives the same trajectory while
# repeatedly returning to the original lookup path.
for (directed in c(FALSE,TRUE)) {
  n <- 1024L
  G <- 6L
  set.seed(166)
  A <- matrix(as.integer(runif(n*n)<.08),n,n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  alpha <- rep_len(c(.25,1.3,1),G)
  for (a in c(1, if (directed) .37 else .5)) {
    z <- rep_len(0:(G-1L),n)
    run <- function(z,draws) BayesSBM:::gibbs_cpp(A,G,draws,z,alpha,a,directed)
    set.seed(298)
    full <- run(z,72L)
    rng <- .Random.seed
    set.seed(298)
    for (j in 0:23) {
      piece <- run(z,3L)
      rows <- j*3L+seq_len(3L)
      stopifnot(identical(piece$clusterList,full$clusterList[rows]),
                identical(piece$lps,full$lps[rows]))
      z <- as.integer(piece$clusterList[[3L]])
    }
    stopifnot(identical(.Random.seed,rng))
  }
}

# Check large-block predictions with noninteger prior shapes. Recounting the
# observed ring edges keeps this independent one-sweep oracle inexpensive.
for (directed in c(FALSE,TRUE)) {
  n <- 1024L
  graph <- igraph::make_ring(n,directed=directed)
  A <- igraph::as_adjacency_matrix(graph,sparse=FALSE)
  edges <- igraph::as_edgelist(graph,names=FALSE)
  alpha <- c(.4,1.2,2.3)
  a <- if (directed) .1 else .5
  joint <- function(z) {
    size <- tabulate(z+1L,3L)
    trials <- outer(size,size)
    diag(trials) <- size*(size-1)
    g <- z[edges[,1]]
    h <- z[edges[,2]]
    if (directed) {
      block <- g+3L*h
    } else {
      block <- pmin(g,h)+3L*pmax(g,h)
      diag(trials) <- diag(trials)/2
      trials[lower.tri(trials)] <- 0
    }
    yes <- matrix(tabulate(1L+block,9L),3L)
    sum(lgamma(alpha+size)-lgamma(alpha)) + lgamma(sum(alpha))-lgamma(sum(alpha)+n) +
      sum(lbeta(a+yes,a+trials-yes)-lbeta(a,a))
  }
  z <- rep_len(0:2,n)
  set.seed(1407)
  fit <- BayesSBM:::gibbs_cpp(A,3L,1L,z,alpha,a,directed)
  final_rng <- .Random.seed
  set.seed(1407)
  for (i in seq_len(n)) {
    lp <- vapply(0:2,function(k) joint(replace(z,i,k)),numeric(1))
    w <- exp(lp-max(lp))
    z[i] <- which(cumsum(w)>runif(1)*sum(w))[1L]-1L
  }
  stopifnot(identical(z,as.integer(fit$clusterList[[1L]])),
            identical(.Random.seed,final_rng), abs(fit$lps[1L]-joint(z))<1e-7)
}

# A three-cycle distinguishes an ECR permutation from its inverse, with an
# empty fourth label to check that its parameters are still present.
pivot <- c(0L,0L,1L,1L,2L,2L)
draw <- matrix(c(1L,1L,2L,2L,0L,0L), nrow=1)
mapped <- BayesSBM:::.align_ecr(list(draw),pivot,rep(1,4),TRUE)
p <- list(proportions=matrix(1:4/10,1), edge_probabilities=array(1:16/17,c(4,4,1)))
aligned <- BayesSBM:::align_parameters_cpp(p,attr(mapped,"permutation"))
old <- c(2L,3L,1L,4L)
stopifnot(identical(as.integer(mapped[[1]]),pivot),
          identical(aligned$proportions[1,],p$proportions[1,old]),
          identical(aligned$edge_probabilities[,,1],p$edge_probabilities[old,old,1]))

single <- ClustSBM(gu,1,sampler="uncollapsed",iterations=1,burnin=0,estimate_evidence=FALSE)
stopifnot(identical(single$parameters$proportions,matrix(1,1,1)),
          identical(dim(single$parameters$edge_probabilities),rep(1L,3)))

# All four sweeps have the same allocation. They remain separately editable
# in R, and the uncollapsed sampler still draws fresh block parameters.
for (sampler in c("collapsed","uncollapsed")) {
  f <- ClustSBM(gu,1,sampler=sampler,iterations=4,burnin=2,estimate_evidence=FALSE)
  reference <- f$clusterList[[1]]
  f$clusterList[[2]][1,1] <- 9L
  stopifnot(identical(f$clusterList[[1]],reference),identical(f$clusterList[[3]],reference),
            f$clusterList[[1]][1,1]==0L,length(unique(f$lps))==1L,
            all(f$membership_matrix==1))
  if (sampler=="uncollapsed")
    stopifnot(length(unique(as.vector(f$parameters$edge_probabilities)))==4L)
}

# Short restarted segments bypass the binary state table. They must match
# the long chain, including scores for states revisited after other draws.
for (directed in c(FALSE,TRUE)) {
  A <- igraph::as_adjacency_matrix(igraph::make_ring(10,directed=directed),sparse=FALSE)
  run <- function(z,n) BayesSBM:::gibbs_cpp(A,2L,n,z,c(.7,1.3),.4,directed)
  start <- rep(0:1,5)
  set.seed(386)
  fit <- run(start,300L)
  rng <- .Random.seed
  set.seed(386)
  for (j in 0:14) {
    piece <- run(start,20L)
    idx <- 20L*j+seq_len(20L)
    stopifnot(identical(piece$clusterList,fit$clusterList[idx]),identical(piece$lps,fit$lps[idx]))
    start <- as.integer(piece$clusterList[[20L]])
  }
  stopifnot(identical(.Random.seed,rng))
}

# Compare adaptive dense-neighbor counting with one-sweep restarts, which
# always use the adjacency lists. Vertex 129 starts a third packed word.
for (directed in c(FALSE,TRUE)) {
  set.seed(193)
  n <- 129L
  A <- matrix(as.integer(runif(n*n)<.45),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  A[1,] <- A[,1] <- 0L
  for (collapsed in c(FALSE,TRUE)) for (G in c(2L,5L)) {
    run <- function(z,draws) BayesSBM:::gibbs_cpp(A,G,draws,z,rep(32,G),1,
                                                  directed,0L,NULL,collapsed,FALSE)
    z <- rep_len(seq_len(G)-1L,n)
    set.seed(98)
    full <- run(z,25L)
    rng <- .Random.seed
    set.seed(98)
    empty <- integer(G)
    for (s in seq_along(full$lps)) {
      one <- run(z,1L)
      stopifnot(identical(one$clusterList[[1L]],full$clusterList[[s]]),
                identical(one$lps,full$lps[s]),identical(one$occupied,full$occupied[s]))
      empty <- empty+one$empty
      z <- as.integer(one$clusterList[[1L]])
    }
    stopifnot(identical(.Random.seed,rng),identical(empty,full$empty))
  }
}

# Isolates, incoming leaves and outgoing leaves can share a conditional.
# Compare every draw with full-dyad updates, including sweeps that change
# both the neighboring cluster and the size of the leaf's own cluster.
for (directed in c(FALSE,TRUE)) for (layout in c("leaves","pairs","isolates","planted","dense")) for (G in c(2L,7L)) {
  n <- if (layout %in% c("planted","dense")) 144L else 68L
  A <- matrix(0L,n,n)
  A[1,2:20] <- A[21:41,2] <- A[3,42:57] <- 1L
  A[1,2] <- A[2,1] <- 1L
  if (layout=="pairs") {
    A[4,5:20] <- A[21:41,4] <- A[42:56,4] <- 1L
    A[57,3] <- 1L
  }
  # More than half the vertices are isolated. Repeated sizes in the next
  # sweep must use that sweep's new proportions and edge probabilities.
  if (layout=="isolates") {
    A[,] <- 0L
    A[1,2:4] <- A[5,3] <- 1L
  }
  if (layout=="planted") {
    set.seed(279)
    groups <- rep_len(seq_len(G),n)
    A <- matrix(as.integer(runif(n*n)<ifelse(outer(groups,groups,"=="),.75,.008)),n)
    # This vertex has weak evidence for any label in an otherwise clear fit.
    A[1L,] <- as.integer(runif(n)<.11)
    diag(A) <- 0L
  }
  if (layout=="dense") {
    A[,] <- 1L
    diag(A) <- 0L
    A[2L,3L] <- A[3L,2L] <- 0L
  }
  if (!directed) A <- pmax(A,t(A))
  graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
  labels <- seq_len(G)
  z <- rep_len(labels-1L,n)
  alpha <- seq_len(G)
  if (G==2L && n==68L) check_sweeps(graph,z,4L,alpha)
  set.seed(291)
  fit <- BayesSBM:::gibbs_cpp(A,G,8L,z,alpha,1,directed,0L,NULL,FALSE,TRUE)
  expected_rng <- .Random.seed
  dyads <- which(if (directed) row(A)!=col(A) else upper.tri(A),arr.ind=TRUE)
  set.seed(291)
  for (s in seq_len(9L)) {
    pi <- numeric(G)
    B <- matrix(0,G,G)
    a <- z[dyads[,1]]+1L
    b <- z[dyads[,2]]+1L
    for (g in labels) {
      pi[g] <- rgamma(1,sum(z==g-1L)+alpha[g])
      for (h in if (directed) labels else g:G) {
        keep <- if (directed) a==g & b==h else pmin(a,b)==g & pmax(a,b)==h
        yes <- sum(A[dyads][keep])
        u <- rgamma(1,yes+1)
        v <- rgamma(1,sum(keep)-yes+1)
        B[g,h] <- u/(u+v)
        if (!directed) B[h,g] <- B[g,h]
      }
    }
    if (s > 1L) stopifnot(max(abs(pi/sum(pi)-fit$parameters$proportions[s-1L,]))<1e-14,
                          max(abs(B-fit$parameters$edge_probabilities[,,s-1L]))<1e-14)
    if (s==9L) break
    for (i in seq_len(n)) {
      lp <- vapply(labels,function(g) {
        p <- B[g,z[-i]+1L]
        out <- sum(ifelse(A[i,-i]==1L,log(p),log1p(-p)))
        if (directed) {
          p <- B[z[-i]+1L,g]
          out <- out+sum(ifelse(A[-i,i]==1L,log(p),log1p(-p)))
        }
        log(pi[g])+out
      },numeric(1))
      weight <- exp(lp-max(lp))
      z[i] <- which(cumsum(weight)>runif(1)*sum(weight))[1L]-1L
    }
    stopifnot(identical(z,as.integer(fit$clusterList[[s]])))
  }
  stopifnot(identical(.Random.seed,expected_rng))
}

# Isolate moves preserve block edge counts. Moving an incident vertex can
# invalidate their conditional even when the cluster sizes recur.
for (directed in c(FALSE,TRUE)) {
  graph <- igraph::add_edges(igraph::make_empty_graph(68,directed),c(1,3,12,48,68,2))
  for (G in c(3L,6L))
    check_sweeps(graph,rep_len(0:(G-1L),68L),2L,rep_len(c(18.5,31),G))
}

# Compare candidate-column predictions with independent full-joint masses.
# The hub has 17 outgoing and 16 incoming ties to its neighboring cluster.
for (directed in c(FALSE,TRUE)) {
  set.seed(193)
  A <- matrix(as.integer(runif(128^2)<.04),128,128)
  A[1,2:18] <- A[2:17,1] <- 1L
  if (!directed) A <- pmax(A,t(A))
  diag(A) <- 0L
  graph <- igraph::graph_from_adjacency_matrix(A,if (directed) "directed" else "undirected")
  z <- rep_len(0:7,128)
  z[2:18] <- 7L
  check_sweeps(graph,z,2L,rep_len(c(18.5,31),8))
}

# Vertices 1 and 2 start in the same cluster with identical within-cluster
# ties but different incoming and outgoing ties to other clusters. Their
# leave-one-out block counts must be distinguished in each direction.
for (directed in c(FALSE,TRUE)) {
  set.seed(193)
  z <- rep(0:7,each=16)
  A <- matrix(as.integer(runif(128^2)<ifelse(outer(z,z,"=="),.65,.04)),128)
  A[1:2,] <- A[,1:2] <- 0L
  A[1:2,3:4] <- A[5,1:2] <- 1L
  A[1,17:18] <- A[33:35,1] <- A[2,33:35] <- A[49:50,2] <- 1L
  if (!directed) A <- pmax(A,t(A))
  diag(A) <- 0L
  graph <- igraph::graph_from_adjacency_matrix(A,if (directed) "directed" else "undirected")
  check_sweeps(graph,z,3L,rep_len(c(18.5,31),8))
}

# This seed crosses the half-occupied boundary in both directions. Restarting
# each sweep forces the predictions to be recomputed at every transition.
set.seed(193)
A <- matrix(as.integer(runif(128^2)<.03),128,128)
A <- pmax(A,t(A))
diag(A) <- 0L
start <- rep_len(0:5,128)
run_segment <- function(z,sweeps)
  BayesSBM:::gibbs_cpp(A,6L,sweeps,z,rep(3,6),.7,FALSE,0L,NULL,TRUE,TRUE)
set.seed(415)
long <- run_segment(start,45L)
rng <- .Random.seed
modes <- long$occupied>3L
stopifnot(any(diff(modes)>0),any(diff(modes)<0))
set.seed(415)
z <- start
for (s in seq_len(45L)) {
  one <- run_segment(z,1L)
  stopifnot(identical(one$clusterList[[1L]],long$clusterList[[s]]),
            identical(one$lps[1L],long$lps[s]))
  z <- as.integer(one$clusterList[[1L]])
}
stopifnot(identical(.Random.seed,rng))

# On an almost complete graph, dyads missing in only one direction still
# influence the Gibbs conditional. Check against the joint over observed dyads.
for (directed in c(FALSE,TRUE)) {
  n <- 128L
  A <- matrix(1,n,n)
  diag(A) <- 0
  A[cbind(c(1,1,2,63,64,127),c(2,64,1,128,127,64))] <- 0
  if (!directed) A <- pmin(A,t(A))
  graph <- igraph::graph_from_adjacency_matrix(A,if (directed) "directed" else "undirected")
  z <- rep_len(0:3,n)
  alpha <- c(.7,1.3,1.9,2.1)
  check_sweeps(graph,z,2L,alpha)

  # Include explicit zeros in the sparse columns as well as implicit gaps.
  sp <- Matrix::sparseMatrix(i=rep(seq_len(n),n),j=rep(seq_len(n),each=n),
                             x=as.vector(A),dims=c(n,n))
  sp <- methods::as(sp,"dgCMatrix")
  for (collapsed in c(TRUE,FALSE)) {
    run <- function(graph) {
      set.seed(319)
      ans <- BayesSBM:::gibbs_cpp(graph,4L,12L,z,alpha,.7,directed,3L,NULL,collapsed,TRUE)
      list(ans=ans,rng=.Random.seed)
    }
    dense <- run(A)
    stopifnot(identical(dense,run(sp)),identical(dense,run(Matrix::drop0(sp))))
    scores <- BayesSBM:::log_posterior_cpp(A,4L,do.call(rbind,dense$ans$clusterList),alpha,.7,directed)
    stopifnot(identical(dense$ans$lps,scores))
  }
}

# Moves by isolated vertices can revisit a size vector with different labels.
# Moving a vertex with observed ties must also invalidate cached conditionals.
graph <- igraph::add_edges(igraph::make_empty_graph(68,directed=TRUE),c(1,2,2,1,4,8))
check_sweeps(graph,rep_len(0:3,68),3L,c(3.2,5.1,3.2,4.7))

# A long chain uses precomputed beta-integral rows. Restarting after each
# sweep uses the on-demand calculation and consumes the same uniforms.
for (directed in c(FALSE,TRUE)) {
  n <- 72L
  k <- 8L
  set.seed(193)
  A <- matrix(as.integer(runif(n*n)<.12),n)
  if (!directed) A <- pmax(A,t(A))
  diag(A) <- 0L
  start <- rep_len(0:4,n)
  start[seq_len(if (directed) 24L else 33L)] <- 0L
  alpha <- rep_len(c(.8,2.4,1.3),k)
  run <- function(z,draws) BayesSBM:::gibbs_cpp(A,k,draws,z,alpha,.6,directed,0L,NULL,TRUE,TRUE)
  set.seed(851)
  chain <- run(start,75L)
  rng <- .Random.seed
  set.seed(851)
  z <- start
  for (i in seq_along(chain$clusterList)) {
    one <- run(z,1L)
    stopifnot(identical(one$clusterList[[1L]],chain$clusterList[[i]]),
              identical(one$lps,chain$lps[i]))
    z <- as.integer(one$clusterList[[1L]])
  }
  stopifnot(identical(.Random.seed,rng))
}

# Concentrated priors use sums of individual logarithms. Compare scored
# allocations to direct sums over independently enumerated observed dyads.
log_product <- function(shape,length) {
  value <- 0
  for (j in seq_len(length)-1L) value <- value + log(shape+j)
  value
}
for (directed in c(FALSE,TRUE)) {
  n <- 180L
  k <- 3L
  alpha <- c(1e10+.125,1e9+.375,1e10+.125)
  a <- 1e12+.375
  set.seed(54)
  A <- matrix(as.integer(runif(n*n)<.12),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  dyads <- which(if (directed) row(A)!=col(A) else upper.tri(A),arr.ind=TRUE)
  z <- rep(c(0:2),c(102,74,4))
  draws <- rbind(z,replace(z,102:103,2L),rev(z))
  reference <- apply(draws,1L,function(labels) {
    score <- -log_product(sum(alpha),n)
    size <- tabulate(labels+1L,k)
    for (g in seq_len(k)) score <- score+log_product(alpha[g],size[g])
    source <- labels[dyads[,1]]+1L
    target <- labels[dyads[,2]]+1L
    for (g in seq_len(k)) for (h in if (directed) seq_len(k) else g:k) {
      keep <- if (directed) source==g & target==h else pmin(source,target)==g & pmax(source,target)==h
      trials <- sum(keep)
      present <- sum(A[dyads][keep])
      term <- log_product(a,present)+log_product(a,trials-present)-log_product(2*a,trials)
      score <- score+term
    }
    score
  })
  actual <- BayesSBM:::log_posterior_cpp(A,k,draws,alpha,a,directed)
  stopifnot(isTRUE(all.equal(as.numeric(reference),actual,tolerance=1e-13)))
}

# Revisiting a labelled partition permits exact reuse, even if a vertex
# has moved through three labels. One-sweep restarts bypass that table.
for (directed in c(FALSE,TRUE)) {
  set.seed(141)
  m <- 28L
  k <- 3L
  core <- rep(0:2,each=m)
  start <- c(core,0L)
  last <- length(start)
  A <- matrix(0L,last,last)
  block <- matrix(as.integer(runif(m*m)<.65),m)
  if (!directed) block[lower.tri(block)] <- t(block)[lower.tri(block)]
  diag(block) <- 0L
  for (g in 0:2) {
    idx <- which(core==g)
    A[idx,idx] <- block
    A[idx[1:8],last] <- 1L
    A[last,idx[if (directed) 6:13 else 1:8]] <- 1L
  }
  run <- function(z,draws,burn=0L)
    BayesSBM:::gibbs_cpp(A,k,draws,z,c(.8,1,1.3),.7,directed,burn,NULL,TRUE,TRUE)
  set.seed(175)
  chain <- run(start,100L,20L)
  rng <- .Random.seed
  stopifnot(length(unique(vapply(chain$clusterList,function(z) as.integer(z[last]),0L)))==k)
  set.seed(175)
  z <- start
  for (s in seq_len(120L)) {
    one <- run(z,1L)
    if (s>20L) stopifnot(identical(one$clusterList[[1L]],chain$clusterList[[s-20L]]),
                          identical(one$lps,chain$lps[s-20L]))
    z <- as.integer(one$clusterList[[1L]])
  }
  stopifnot(identical(.Random.seed,rng))
}

# Short restarts use on-demand gamma evaluations. The long chain reads from
# the log-gamma grid, including when a fractional shape is close to an exact
# half or when adding one changes the rounding at a power of two. Dense
# graphs exercise the grid with few missing ties and many observed ties.
for (density in c(.1,.94)) for (directed in c(FALSE,TRUE)) for (a0 in c(.3,.5,.5+2^-37,1,1023.7)) {
  n <- 160L
  k <- 3L
  start <- rep_len(0:2,n)
  set.seed(193)
  A <- matrix(as.integer(runif(n*n)<density),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  run <- function(z,draws) BayesSBM:::gibbs_cpp(A,k,draws,z,c(18.5,31,18.5),a0,directed)
  set.seed(47)
  full <- run(start,80L)
  rng <- .Random.seed
  set.seed(47)
  z <- start
  empty <- integer(k)
  for (from in seq.int(1L,80L,by=10L)) {
    part <- run(z,10L)
    idx <- from + 0:9
    stopifnot(identical(full$clusterList[idx],part$clusterList),
              identical(full$lps[idx],part$lps),identical(full$occupied[idx],part$occupied))
    empty <- empty+part$empty
    z <- as.integer(part$clusterList[[10L]])
  }
  stopifnot(identical(rng,.Random.seed),all(full$empty==empty))
}

# With many empty labels, a reciprocal arc and two arcs joining the same
# blocks still contribute separately when a vertex changes cluster.
for (directed in c(FALSE,TRUE)) {
  graph <- igraph::make_empty_graph(8,directed=directed)
  edges <- c(1,2,2,3,3,1,5,6)
  if (directed) edges <- c(edges,2,1,6,5)
  graph <- igraph::add_edges(graph,edges)
  check_sweeps(graph,c(2L,2L,2L,0L,0L,0L,0L,0L),5L,alpha=rep(.4,25))
}

# The long run indexes the other labels directly, including labels above
# seven. Short restarts compute the same conditionals from scratch.
for (directed in c(FALSE,TRUE)) for (G in c(3L,12L)) {
  initial <- if (G==3L) c(2L,2L,0L,0L,1L,1L) else c(11L,0L,8L,3L)
  graph <- igraph::make_ring(length(initial),directed=directed)
  A <- igraph::as_adjacency_matrix(graph,sparse=FALSE)
  run <- function(z,draws) BayesSBM:::gibbs_cpp(A,G,draws,z,rep_len(c(.5,1,2),G),.7,directed)
  set.seed(913L)
  whole <- run(initial,1024L)
  endpoint <- .Random.seed
  set.seed(913L)
  z <- initial
  for (start in seq.int(1L,1024L,by=32L)) {
    part <- run(z,32L)
    idx <- start + 0:31
    stopifnot(identical(whole$clusterList[idx],part$clusterList),
              identical(whole$lps[idx],part$lps),identical(whole$occupied[idx],part$occupied))
    z <- as.integer(part$clusterList[[32L]])
  }
  stopifnot(identical(endpoint,.Random.seed))
}

# Exchangeable empty labels may change position in the categorical sum.
# Compare long-chain reuse with short restarts, including per-label emptiness.
for (directed in c(FALSE,TRUE)) {
  G <- 24L
  graph <- igraph::make_ring(6L,directed=directed)
  A <- igraph::as_adjacency_matrix(graph,sparse=FALSE)
  initial <- c(23L,0L,23L,5L,6L,5L)
  run <- function(z,S) BayesSBM:::gibbs_cpp(A,G,S,z,rep(1,G),.7,directed)
  set.seed(193)
  whole <- run(initial,512L)
  endpoint <- .Random.seed
  set.seed(193)
  z <- initial
  empty <- integer(G)
  for (from in seq.int(1L,512L,by=32L)) {
    part <- run(z,32L)
    idx <- from+0:31
    stopifnot(identical(whole$clusterList[idx],part$clusterList),
              identical(whole$lps[idx],part$lps),identical(whole$occupied[idx],part$occupied))
    empty <- empty+part$empty
    z <- as.integer(part$clusterList[[32L]])
  }
  stopifnot(identical(endpoint,.Random.seed),all(whole$empty==empty))
}

# Changing which labels are occupied must clear the preceding counts even
# when the network is stored by its missing dyads.
for (directed in c(FALSE,TRUE)) {
  n <- 128L
  G <- 32L
  A <- matrix(1L,n,n)
  diag(A) <- 0L
  A[2L,3L] <- 0L
  if (!directed) A[3L,2L] <- 0L
  graph <- BayesSBM:::prepare_network_cpp(A,directed)
  partitions <- t(vapply(list(0:31, c(0L,31L), c(5L,13L,29L), 1L, 3:29, c(31L,0L)),
                         rep_len,integer(n),length.out=n))
  score <- function(z) BayesSBM:::log_posterior_cpp(graph,G,z,rep_len(c(.25,1),G),.7,directed)
  fresh <- vapply(seq_len(nrow(partitions)),function(j) score(partitions[j,,drop=FALSE]),numeric(1))
  stopifnot(identical(score(partitions),fresh))
}

# Straddle the bounded size index at 64 members. Short restarts bypass
# the row table while preserving the node order and random inputs.
for (directed in c(FALSE,TRUE)) {
  n <- 321L
  G <- 48L
  initial <- c(rep(0:2,c(63L,64L,65L)),rep_len(3:47,n-192L))
  set.seed(193)
  A <- matrix(as.integer(runif(n*n)<.03),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  alpha <- rep_len(c(.4,1,1.3),G)
  run <- function(z,S) BayesSBM:::gibbs_cpp(A,G,S,z,alpha,.7,directed)
  set.seed(217)
  whole <- run(initial,72L)
  endpoint <- .Random.seed
  set.seed(217)
  z <- initial
  empty <- integer(G)
  for (from in c(1L,25L,49L)) {
    part <- run(z,24L)
    idx <- from+0:23
    stopifnot(identical(whole$clusterList[idx],part$clusterList),
              identical(whole$lps[idx],part$lps),identical(whole$occupied[idx],part$occupied))
    empty <- empty+part$empty
    z <- as.integer(part$clusterList[[24L]])
  }
  stopifnot(identical(endpoint,.Random.seed),all(whole$empty==empty))
}

# Breaking the chain into short runs disables the recurring-partition table.
# Four ambiguous vertices move between clusters while the clique labels recur.
for (directed in c(FALSE,TRUE)) {
  set.seed(141)
  core <- rep(0:5,each=32L)
  z <- c(core,0:1,0:1)
  A <- matrix(0L,length(z),length(z))
  block <- matrix(as.integer(runif(32^2)<.65),32L)
  if (!directed) block[lower.tri(block)] <- t(block)[lower.tri(block)]
  diag(block) <- 0L
  for (g in 0:5) {
    nodes <- which(core==g)
    A[nodes,nodes] <- block
  }
  for (i in seq.int(length(core)+1L,length(z))) {
    inc <- sample.int(32L,8L)
    out <- if (directed) sample.int(32L,8L) else inc
    A[c(inc,32L+inc),i] <- 1L
    A[i,c(out,32L+out)] <- 1L
  }
  run <- function(z,draws) BayesSBM:::gibbs_cpp(A,6L,draws,z,rep(1,6),1,directed)
  set.seed(217)
  full <- run(z,96L)
  rng <- .Random.seed
  set.seed(217)
  for (offset in seq(0L,80L,16L)) {
    short <- run(z,16L)
    idx <- offset+seq_len(16L)
    stopifnot(identical(short$clusterList,full$clusterList[idx]),
              identical(short$lps,full$lps[idx]),identical(short$occupied,full$occupied[idx]))
    z <- as.integer(short$clusterList[[16L]])
  }
  stopifnot(identical(.Random.seed,rng), length(unique(full$clusterList))>1L)
}

# Short restarted chains use the original lgamma calculation. A longer chain
# can grow its table as the graph moves away from its starting cluster sizes.
for (a in c(.5,.7,1)) for (directed in c(FALSE,TRUE)) {
  set.seed(193)
  n <- 192L
  G <- 6L
  A <- matrix(as.integer(runif(n*n)<.06),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  z <- rep_len(0:(G-1L),n)
  run <- function(z,draws) BayesSBM:::gibbs_cpp(A,G,draws,z,rep(1,G),a,directed)
  set.seed(217)
  full <- run(z,96L)
  rng <- .Random.seed
  set.seed(217)
  for (offset in seq(0L,80L,16L)) {
    short <- run(z,16L)
    idx <- offset+seq_len(16L)
    stopifnot(identical(short$clusterList,full$clusterList[idx]),
              identical(short$lps,full$lps[idx]),identical(short$occupied,full$occupied[idx]))
    z <- as.integer(short$clusterList[[16L]])
  }
  stopifnot(identical(.Random.seed,rng))
}

# A prepared graph reuses numerical tables across chains. The ordered
# Dirichlet shapes distinguish allocation weights even with the same beta prior.
set.seed(941)
tiny <- matrix(sample(0:1,49L,replace=TRUE),7L)
diag(tiny) <- 0L
prepared <- BayesSBM:::prepare_network_cpp(tiny,TRUE)
for (k in c(2L,3L,3L,2L)) for (a in c(.7,1)) for (h in 1:3) {
  alpha <- if (h==2L) rep_len(c(.8,1,1.3),k) else rep(1,k)
  z <- rep_len(seq_len(k)-1L,nrow(tiny))
  run <- function(graph) {
    set.seed(204L+h)
    nested <- FALSE
    progress <- function(s) {
      if (!nested && h==3L) {
        nested <<- TRUE
        BayesSBM:::log_posterior_cpp(graph,k,matrix(z,1L),alpha,a+1,TRUE)
      }
    }
    fit <- BayesSBM:::gibbs_cpp(graph,k,200L,z,alpha,a,TRUE,40L,progress)
    list(fit,.Random.seed)
  }
  stopifnot(identical(run(prepared),run(tiny)))
}

# A short chain must use the fractional indexing of a grid warmed earlier.
set.seed(191)
network <- matrix(as.integer(runif(192L^2)<.09),192L)
diag(network) <- 0L
prepared <- BayesSBM:::prepare_network_cpp(network,TRUE)
for (a in c(.5,.7,1)) {
  z <- rep_len(0:2,192L)
  invisible(BayesSBM:::gibbs_cpp(prepared,3L,100L,z,rep(1,3),a,TRUE))
  run <- function(graph) {
    set.seed(608L)
    out <- BayesSBM:::gibbs_cpp(graph,3L,8L,z,rep(1,3),a,TRUE)
    list(out,.Random.seed)
  }
  stopifnot(identical(run(network),run(prepared)))
}

# Short restarted segments force the ordinary site updates. A long binary
# chain on the same input can switch from hashed to directly indexed weights.
for (kind in c("Mersenne-Twister","L'Ecuyer-CMRG")) for (directed in c(FALSE,TRUE)) {
  RNGkind(kind)
  set.seed(193)
  A <- matrix(as.integer(runif(256)<.43),16L)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  initial <- rep(0:1,8L)
  run <- function(graph,S,z) BayesSBM:::gibbs_cpp(graph,2L,S,z,c(1,.7),1,directed)
  prepared <- BayesSBM:::prepare_network_cpp(A,directed)
  for (seed in 19:20) {
    set.seed(seed)
    full <- run(prepared,4096L,initial)
    endpoint <- .Random.seed
    set.seed(seed)
    z <- initial
    empty <- integer(2L)
    for (j in 0:127) {
      chunk <- run(A,32L,z)
      idx <- 32L*j+seq_len(32L)
      stopifnot(identical(chunk$clusterList,full$clusterList[idx]),
                identical(chunk$lps,full$lps[idx]),identical(chunk$occupied,full$occupied[idx]))
      empty <- empty+chunk$empty
      z <- as.integer(chunk$clusterList[[32L]])
    }
    stopifnot(identical(endpoint,.Random.seed),identical(empty,full$empty))
  }
}

# Compare the two-cluster block updates against short, ordinary Gibbs runs
# on both sides of the bit-mask and predictive-table size limits.
for (n in c(34L,64L,65L,257L)) for (directed in c(FALSE,TRUE)) {
  set.seed(193L)
  density <- if (n %% 2L) .91 else .12
  A <- matrix(as.integer(runif(n*n)<density),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  initial <- rep_len(0:1,n)
  shape <- if (directed) .7 else 1e5
  run <- function(S,z) BayesSBM:::gibbs_cpp(A,2L,S,z,c(.8,1.3),shape,directed)
  set.seed(201L)
  full <- run(160L,initial)
  endpoint <- .Random.seed
  set.seed(201L)
  z <- initial
  empty <- integer(2L)
  for (j in 0:4) {
    chunk <- run(32L,z)
    idx <- 32L*j+seq_len(32L)
    stopifnot(identical(chunk$clusterList,full$clusterList[idx]),
              identical(chunk$lps,full$lps[idx]),identical(chunk$occupied,full$occupied[idx]))
    empty <- empty+chunk$empty
    z <- as.integer(chunk$clusterList[[32L]])
  }
  stopifnot(identical(endpoint,.Random.seed),identical(empty,full$empty))
}

# An uncollapsed reference enumerates the current neighbors of each vertex.
# Exercise the highest mask bit and asymmetric incoming and outgoing ties.
for (directed in c(FALSE,TRUE)) for (G in c(2L,5L)) {
  n <- 64L
  set.seed(193L)
  A <- matrix(as.integer(runif(n*n)<.43),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  start <- rep_len(seq_len(G)-1L,n)
  set.seed(217L)
  fit <- BayesSBM:::gibbs_cpp(A,G,6L,start,rep(1,G),1,directed,
                              collapsed=FALSE,keep_parameters=FALSE)
  endpoint <- .Random.seed
  set.seed(217L)
  z <- start+1L
  for (s in seq_along(fit$lps)) {
    log_pi <- numeric(G)
    yes <- no <- matrix(0,G,G)
    for (g in seq_len(G)) {
      log_pi[g] <- log(rgamma(1,1+sum(z==g)))
      for (h in if (directed) seq_len(G) else g:G) {
        dyads <- outer(z==g,z==h,"&")
        if (g==h && !directed) dyads <- dyads & upper.tri(A) else diag(dyads) <- FALSE
        edges <- sum(A[dyads])
        x <- rgamma(1,1+edges)
        y <- rgamma(1,1+sum(dyads)-edges)
        ratio <- min(x,y)/max(x,y)
        hi <- -log1p(ratio)
        lo <- log(ratio)+hi
        yes[g,h] <- if (x>=y) hi else lo
        no[g,h] <- if (x>=y) lo else hi
        if (!directed) {
          yes[h,g] <- yes[g,h]
          no[h,g] <- no[g,h]
        }
      }
    }
    for (i in seq_len(n)) {
      others <- seq_len(n)!=i
      log_prob <- vapply(seq_len(G),function(g) {
        h <- z[others]
        val <- log_pi[g]+sum(ifelse(A[i,others]==1L,yes[g,h],no[g,h]))
        if (directed) val <- val+sum(ifelse(A[others,i]==1L,yes[h,g],no[h,g]))
        val
      },numeric(1))
      p <- exp(log_prob-max(log_prob))
      z[i] <- which(cumsum(p)>runif(1)*sum(p))[1L]
    }
    stopifnot(identical(z-1L,as.integer(fit$clusterList[[s]])))
  }
  stopifnot(identical(.Random.seed,endpoint))
}

# Score retained uncollapsed draws independently from all observed dyads.
# Include both directions of one absent tie and some one-way missing ties.
for (directed in c(FALSE,TRUE)) {
  n <- 160L
  G <- 6L
  A <- matrix(1L,n,n)
  gaps <- cbind(c(1L,2L,1L,5L,6L,11L),c(2L,1L,5L,6L,9L,1L))
  A[gaps] <- 0L
  if (!directed) A[gaps[,2:1]] <- 0L
  diag(A) <- 0L
  dyads <- which(if (directed) row(A)!=col(A) else upper.tri(A),arr.ind=TRUE)
  present <- as.logical(A[dyads])
  alpha <- rep_len(c(1.2,3),G)
  a <- .7
  score <- function(z) {
    g <- z[dyads[,1L]]
    h <- z[dyads[,2L]]
    block <- if (directed) g+G*h else pmin(g,h)+G*pmax(g,h)
    yes <- tabulate(block[present]+1L,G*G)
    no <- tabulate(block[!present]+1L,G*G)
    lgamma(sum(alpha))-lgamma(sum(alpha)+n)+sum(lgamma(alpha+tabulate(z+1L,G))-lgamma(alpha))+
      sum(lbeta(a+yes,a+no)-lbeta(a,a))
  }
  set.seed(719)
  fit <- BayesSBM:::gibbs_cpp(A,G,40L,rep_len(0:2,n),alpha,a,directed,5L,NULL,FALSE,TRUE)
  stopifnot(max(abs(vapply(fit$clusterList,score,numeric(1))-fit$lps))<1e-8,
            length(unique(fit$lps))>1L)
}

# On eight vertices, ordered occupied labels may recur with different numbers.
# A one-sweep restart supplies uncached site probabilities and posterior scores.
for (directed in c(FALSE, TRUE)) {
  set.seed(319)
  A <- matrix(as.integer(runif(64L) < .4), 8L)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  G <- 6L
  start <- c(5L, 1L, 3L, 0L, 4L, 2L, 1L, 4L)
  graph <- BayesSBM:::prepare_network_cpp(A,directed)
  run <- function(z, draws)
    BayesSBM:::gibbs_cpp(graph,G,draws,z,rep(1,G),.7,directed)
  set.seed(87)
  chain <- run(start,512L)
  endpoint <- .Random.seed
  set.seed(87)
  z <- start
  for (j in seq_along(chain$lps)) {
    step <- run(z,1L)
    stopifnot(identical(step$clusterList[[1L]],chain$clusterList[[j]]),
              identical(step$lps[1L],chain$lps[j],num.eq=FALSE))
    z <- as.integer(step$clusterList[[1L]])
  }
  stopifnot(identical(endpoint,.Random.seed), any(chain$occupied<G))
}

# Every arc and its reverse contribute separate directed block factors.
# Removing one reverse arc must switch back to distinct neighbor counts.
set.seed(147)
n <- 128L
A <- matrix(as.integer(runif(n*n)<.025),n)
A <- pmax(A,t(A))
diag(A) <- 0L
A[1,2] <- A[2,1] <- 1L
for (reverse in 0:1) {
  A[2,1] <- reverse
  graph <- igraph::graph_from_adjacency_matrix(A,mode="directed")
  check_sweeps(graph,rep_len(0:5,n),2L,rep_len(c(1.5,2.1),6))
  set.seed(87)
  raw <- BayesSBM:::gibbs_cpp(A,6L,4L,rep_len(0:5,n),rep(1,6),.7,TRUE,
                               collapsed=FALSE)
  B <- raw$parameters$edge_probabilities
  stopifnot(any(B[1,2,]!=B[2,1,]))
}

# Compare the sparse four- and five-cluster updates with full joint masses.
# The two endpoints of a single one-way arc can change labels during the scan.
for (directed in c(FALSE,TRUE)) {
  n <- 512L
  G <- if (directed) 4L else 5L
  set.seed(319)
  A <- matrix(as.integer(runif(n*n)<.006),n)
  A <- pmax(A,t(A))
  diag(A) <- 0L
  A[1L,n] <- 1L
  A[n,1L] <- as.integer(!directed)
  graph <- BayesSBM:::prepare_network_cpp(A,directed)
  alpha <- rep_len(c(.8,2),G)
  z <- rep_len(seq_len(G)-1L,n)
  set.seed(93)
  chain <- BayesSBM:::gibbs_cpp(graph,G,2L,z,alpha,.6,directed)
  endpoint <- .Random.seed
  set.seed(93)
  for (draw in chain$clusterList) {
    for (i in seq_along(z)) {
      choices <- matrix(z,G,n,byrow=TRUE)
      choices[,i] <- seq_len(G)-1L
      lp <- BayesSBM:::log_posterior_cpp(graph,G,choices,alpha,.6,directed)
      weights <- exp(lp-max(lp))
      z[i] <- which(cumsum(weights)>runif(1L)*sum(weights))[1L]-1L
    }
    stopifnot(identical(z,as.integer(draw)))
  }
  stopifnot(identical(.Random.seed,endpoint))
}

# Revisits to a small labelled partition have the same integrated score,
# while each uncollapsed draw still has its own conditional parameters.
for (directed in c(FALSE,TRUE)) {
  A <- igraph::as_adjacency_matrix(igraph::make_ring(6,directed=directed),sparse=FALSE)
  z <- rep(0:2,2)
  sample_chain <- function(z,draws,save)
    BayesSBM:::gibbs_cpp(A,3L,draws,z,c(.5,1,2),.7,directed,0L,NULL,FALSE,save,save)
  set.seed(319)
  chain <- sample_chain(z,256L,TRUE)
  set.seed(319)
  for (i in seq_len(256L)) {
    step <- sample_chain(z,1L,FALSE)
    z <- as.integer(step$clusterList[[1L]])
    stopifnot(identical(step$lps[1L],chain$lps[i]),
              identical(step$clusterList[[1L]],chain$clusterList[[i]]))
  }
  stopifnot(identical(chain$allocation_rng,.Random.seed))
  ids <- vapply(chain$clusterList,function(x) sum(x*3^(0:5)),numeric(1))
  revisit <- which(duplicated(ids) & ids!=c(-1,head(ids,-1)))[1L]
  original <- match(ids[revisit],ids)
  stopifnot(!is.na(revisit),
            !identical(chain$parameters$edge_probabilities[,,original],
                       chain$parameters$edge_probabilities[,,revisit]))
  expected <- chain$clusterList[[original]][1]
  chain$clusterList[[revisit]][1] <- -1L
  stopifnot(identical(chain$clusterList[[original]][1],expected))
}
