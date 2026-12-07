# Run from sbm-sandbox with the installed BayesSBM version to be measured.
# Rscript BayesSBM/tools/check-performance.R benchmark [iterations] [burnin]
# Rscript BayesSBM/tools/check-performance.R lower-chains
# Rscript BayesSBM/tools/check-performance.R empty-evidence
# Rscript BayesSBM/tools/check-performance.R empty-candidates
# Rscript BayesSBM/tools/check-performance.R occupied-blocks
# Rscript BayesSBM/tools/check-performance.R small-blocks
# Rscript BayesSBM/tools/check-performance.R repeated-assignments
# Rscript BayesSBM/tools/check-performance.R ordered-labels
# Rscript BayesSBM/tools/check-performance.R reciprocal
# Rscript BayesSBM/tools/check-performance.R sparse-columns
# Rscript BayesSBM/tools/check-performance.R empty-label-scores
# Rscript BayesSBM/tools/check-performance.R initialization-columns
# Rscript BayesSBM/tools/check-performance.R combined-profiles
# Rscript BayesSBM/tools/check-performance.R mini-batch-initialization
# Rscript BayesSBM/tools/check-performance.R medium-networks
# Rscript BayesSBM/tools/check-performance.R recurring-partitions [iterations] [chains]
# Rscript BayesSBM/tools/check-performance.R adaptive-binary
# Rscript BayesSBM/tools/check-performance.R binary-blocks
# Rscript BayesSBM/tools/check-performance.R small-neighborhoods
# Rscript BayesSBM/tools/check-performance.R independent-evidence
# Rscript BayesSBM/tools/check-performance.R shared-prior-tables
# Rscript BayesSBM/tools/check-performance.R posterior-relabelling
# Rscript BayesSBM/tools/check-performance.R membership-counts
# Rscript BayesSBM/tools/check-performance.R binary-summaries
# Rscript BayesSBM/tools/check-performance.R recurring-labels
# Rscript BayesSBM/tools/check-performance.R refit-initialization
# Rscript BayesSBM/tools/check-performance.R adaptive-gamma
# Rscript BayesSBM/tools/check-performance.R block-ratios
# Rscript BayesSBM/tools/check-performance.R independent-graphs
# Rscript BayesSBM/tools/check-performance.R small-graphs
# Rscript BayesSBM/tools/check-performance.R retained-partitions
# Rscript BayesSBM/tools/check-performance.R repeated-summaries
# Rscript BayesSBM/tools/check-performance.R posterior-scores
# Rscript BayesSBM/tools/check-performance.R allocation-odds
# Rscript BayesSBM/tools/check-performance.R worker-transfers
# Rscript BayesSBM/tools/check-performance.R near-complete
# Rscript BayesSBM/tools/check-performance.R quiet-uncollapsed
# Rscript BayesSBM/tools/check-performance.R binary-evidence
# Rscript BayesSBM/tools/check-performance.R repeated-profiles
# Rscript BayesSBM/tools/check-performance.R graph-setup
# Rscript BayesSBM/tools/check-performance.R sparse-input
# Rscript BayesSBM/tools/check-performance.R dense-starts
# Rscript BayesSBM/tools/check-performance.R sparse-binary
# Rscript BayesSBM/tools/check-performance.R prior-shapes
# Rscript BayesSBM/tools/check-performance.R beta-rows
# Rscript BayesSBM/tools/check-performance.R leaves
# Rscript BayesSBM/tools/check-performance.R two-edges
# Rscript BayesSBM/tools/check-performance.R dense
# Rscript BayesSBM/tools/check-performance.R dense-predictions [n0]
# Rscript BayesSBM/tools/check-performance.R isolates
# Rscript BayesSBM/tools/check-performance.R extreme-density
# Rscript BayesSBM/tools/check-performance.R sim01
# Rscript BayesSBM/tools/check-performance.R samplers
args <- commandArgs(trailingOnly = TRUE)
library(BayesSBM)

if (identical(args[1], "benchmark")) {
  graph <- igraph::make_graph("Zachary")
  settings <- list(Y = graph)
  if (length(args) > 1) settings$iterations <- as.integer(args[2])
  if (length(args) > 2) settings$burnin <- as.integer(args[3])
  timing <- system.time(fits <- do.call(ClustSBM, settings))
  stopifnot(all(is.finite(vapply(fits, "[[", numeric(1), "log_marginal_likelihood"))))
  print(fits)
  print(timing)
} else if (identical(args,"retained-partitions")) {
  for (directed in c(FALSE,TRUE)) {
    n <- 10L
    G <- 2L
    graph <- igraph::make_ring(n,directed=directed)
    timing <- system.time(fit <- ClustSBM(graph,G,init=list(rep(0:1,5)),iterations=40000L,
                                          burnin=2000L,sampler="uncollapsed",progress=FALSE))
    elapsed <- function(f) median(replicate(9L,system.time(f())[[3L]]))
    rows <- fit$clusterList
    stopifnot(identical(BayesSBM:::.allocation_matrix(rows),do.call(rbind,rows)))
    print(data.frame(directed,fit_seconds=timing[[3L]],
                     rbind_seconds=elapsed(function() do.call(rbind,rows)),
                     matrix_seconds=elapsed(function() BayesSBM:::.allocation_matrix(rows))))
  }
} else if (identical(args,"repeated-summaries")) {
  G <- 4L
  n <- 45L
  set.seed(213L)
  pivot <- rep_len(0:3,n)
  bank <- replicate(5000L,matrix(sample(pivot),1L),simplify=FALSE)
  draws <- sample(bank,40000L,TRUE)
  align <- function() BayesSBM:::align_ecr_cpp(draws,pivot,G,list(0:3),TRUE)
  aligned <- align()
  eligible <- seq_along(draws)
  count <- function() BayesSBM:::membership_frequencies_cpp(aligned,eligible,G)
  elapsed <- function(f) median(replicate(7L,system.time(for (i in 1:5) f())[[3L]]))/5
  rows <- do.call(rbind,aligned)
  stopifnot(identical(count(),vapply(0:3,function(g) colMeans(rows==g),numeric(n))))
  packed <- BayesSBM:::.pack_worker_fit(list(clusterList=draws,empty=integer(G)))
  print(data.frame(ecr_seconds=elapsed(align),membership_seconds=elapsed(count),
                   distinct_rows_sent=ncol(packed$clusterList),retained=length(draws)))
} else if (identical(args,"worker-transfers")) {
  for (planted in c(TRUE,FALSE)) {
    n <- if (planted) 3200L else 800L
    G <- 4L
    z <- rep_len(0:(G-1L),n)
    set.seed(193L)
    i <- rep(seq_len(n),each=14L)
    j <- sample.int(n,length(i),replace=TRUE)
    if (planted) j <- z[i]+1L+G*(sample.int(n/G,length(i),replace=TRUE)-1L)
    keep <- i!=j
    A <- Matrix::sparseMatrix(i=i[keep],j=j[keep],dims=c(n,n),x=1)
    A@x[] <- 1
    net <- BayesSBM:::prepare_network_cpp(A,TRUE)
    set.seed(217L)
    fit <- BayesSBM:::gibbs_cpp(net,G,1000L,z,rep(1,G),1,TRUE,200L,NULL,FALSE,TRUE)
    packed <- BayesSBM:::.pack_worker_fit(fit)
    before <- serialize(fit,NULL,xdr=FALSE)
    after <- serialize(packed,NULL,xdr=FALSE)
    stopifnot(identical(unserialize(before),BayesSBM:::.unpack_worker_fit(unserialize(after))))
    print(data.frame(n,draws=length(fit$lps),transmitted_rows=if (is.raw(packed$clusterList)) ncol(packed$clusterList) else length(packed$clusterList),
                     original_bytes=length(before),packed_bytes=length(after)),row.names=FALSE)
  }
} else if (identical(args,"near-complete")) {
  n <- 800L
  for (directed in c(TRUE,FALSE)) {
    set.seed(193L)
    A <- matrix(1L,n,n)
    i <- sample.int(n,8L,replace=TRUE)
    j <- sample.int(n,8L,replace=TRUE)
    A[cbind(i,j)] <- 0L
    if (!directed) A[cbind(j,i)] <- 0L
    diag(A) <- 0L
    net <- BayesSBM:::prepare_network_cpp(A,directed)
    for (G in c(2L,6L,12L,20L)) {
      z <- rep_len(seq_len(G)-1L,n)
      run <- function() {
        set.seed(217L)
        BayesSBM:::gibbs_cpp(net,G,1000L,z,rep(1,G),1,directed,2000L,NULL,FALSE,TRUE)
      }
      reference <- run()
      state <- .Random.seed
      times <- replicate(5L,{
        gc()
        elapsed <- system.time(value <- run())[["elapsed"]]
        stopifnot(identical(reference,value,num.eq=FALSE),identical(state,.Random.seed))
        elapsed
      })
      print(data.frame(version=as.character(packageVersion("BayesSBM")),n,G,directed,
                       median_seconds=median(times)),row.names=FALSE)
    }
  }
} else if (identical(args,"independent-graphs")) {
  n <- 3200L
  for (directed in c(TRUE,FALSE)) {
    set.seed(193)
    graphs <- lapply(seq_len(4L),function(k) {
      i <- sample.int(n,8*n,replace=TRUE)
      j <- sample.int(n,8*n,replace=TRUE)
      keep <- i!=j
      A <- Matrix::sparseMatrix(i=i[keep],j=j[keep],dims=c(n,n),x=1)
      if (!directed) A <- A+Matrix::t(A)
      A@x[] <- 1
      A
    })
    for (G in c(2L,6L)) {
      z <- rep_len(seq_len(G)-1L,n)
      run <- function() {
        set.seed(217L)
        lapply(graphs,function(A) {
          net <- BayesSBM:::prepare_network_cpp(A,directed)
          BayesSBM:::gibbs_cpp(net,G,160L,z,rep(1,G),1,directed,40L)
        })
      }
      reference <- run()
      rng <- .Random.seed
      times <- replicate(5L,{
        gc()
        elapsed <- system.time(value <- run())[["elapsed"]]
        stopifnot(identical(reference,value,num.eq=FALSE),identical(.Random.seed,rng))
        elapsed
      })
      print(data.frame(version=as.character(packageVersion("BayesSBM")),n,G,directed,
                       graphs=length(graphs),median_seconds=median(times)),row.names=FALSE)
    }
  }
} else if (identical(args,"block-ratios")) {
  for (sparse in c(TRUE,FALSE)) for (directed in c(TRUE,FALSE)) {
    n <- if (sparse) 3200L else 500L
    set.seed(193)
    if (sparse) {
      i <- sample.int(n,8*n,replace=TRUE)
      j <- sample.int(n,8*n,replace=TRUE)
      keep <- i!=j
      A <- Matrix::sparseMatrix(i=i[keep],j=j[keep],dims=c(n,n),x=1)
      if (!directed) A <- A+Matrix::t(A)
      A@x[] <- 1
    } else {
      A <- matrix(as.integer(runif(n*n)<.45),n)
      if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
      diag(A) <- 0L
    }
    for (G in if (sparse) c(2L,6L,12L) else c(2L,6L)) {
      z <- rep_len(seq_len(G)-1L,n)
      draws <- if (G==2L) 600L else 200L
      run <- function() {
        net <- BayesSBM:::prepare_network_cpp(A,directed)
        set.seed(217L)
        BayesSBM:::gibbs_cpp(net,G,draws,z,rep(1,G),1,directed,40L)
      }
      reference <- run()
      rng <- .Random.seed
      seconds <- replicate(7L,{
        gc()
        elapsed <- system.time(result <- run())[["elapsed"]]
        stopifnot(identical(result,reference,num.eq=FALSE),identical(.Random.seed,rng))
        elapsed
      })
      print(data.frame(version=as.character(packageVersion("BayesSBM")),
                       n,G,directed,median_seconds=median(seconds)),row.names=FALSE)
    }
  }
} else if (identical(args,"empty-label-scores")) {
  n <- G <- 128L
  S <- 30000L
  for (directed in c(FALSE,TRUE)) for (density in c(.03,.999)) {
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<density),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- BayesSBM:::prepare_network_cpp(A,directed)
    labels <- t(replicate(S,sample.int(G,3L)[sample.int(3L,n,replace=TRUE)]-1L))
    alpha <- rep_len(c(.25,1.3,1),G)
    run <- function() BayesSBM:::log_posterior_cpp(graph,G,labels,alpha,.7,directed)
    times <- replicate(7L,system.time(invisible(run()))[["elapsed"]])
    print(data.frame(n,G,directed,density,S,seconds=median(times)))
  }
} else if (length(args)==1L && args %in% c("reciprocal","sparse-columns")) {
  n <- 3200L
  set.seed(193)
  i <- sample.int(n,14L*n,TRUE)
  j <- sample.int(n,length(i),TRUE)
  keep <- i!=j
  A <- Matrix::sparseMatrix(i=i[keep],j=j[keep],dims=c(n,n),x=1)
  reciprocal <- args=="reciprocal"
  if (reciprocal) A <- A+Matrix::t(A)
  A@x[] <- 1
  graph <- igraph::graph_from_adjacency_matrix(A,mode="directed")
  for (G in if (reciprocal) c(6L,12L) else c(4L,5L)) {
    start <- rep_len(seq_len(G)-1L,n)
    run <- function() ClustSBM(graph,G,init=list(start),iterations=1000L,burnin=200L,
                               a0=1,n0=20,seed=217L,cores=1L,progress=FALSE,
                               estimate_evidence=FALSE)
    times <- replicate(5L,{
      gc()
      system.time(invisible(run()))[["elapsed"]]
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),
                     n,G,median_seconds=median(times)),row.names=FALSE)
  }
} else if (identical(args,"ordered-labels")) {
  for (sizes in list(c(7L,6L),c(8L,6L),c(6L,10L))) for (directed in c(TRUE,FALSE)) {
    n <- sizes[1L]
    G <- sizes[2L]
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<.4),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    z <- rep_len(seq_len(G)-1L,n)
    run <- function() {
      set.seed(217L)
      BayesSBM:::gibbs_cpp(A,G,50000L,z,rep(1,G),1,directed,200L)
    }
    times <- replicate(7L,{
      gc()
      system.time(for (i in seq_len(5L)) invisible(run()))[["elapsed"]]/5
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),
                     n,G,directed,median_seconds=median(times)),row.names=FALSE)
  }
} else if (identical(args,"repeated-assignments")) {
  for (n in c(6L,34L,64L)) for (directed in c(FALSE,TRUE)) {
    G <- if (n==64L) 24L else 48L
    z <- rep_len(seq_len(G)-1L,n)
    set.seed(193)
    p <- if (n==6L) .30 else ifelse(outer(z,z,"=="),.95,.01)
    A <- matrix(as.integer(runif(n*n)<p),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,init=list(z),iterations=20000L,burnin=200L,
                               seed=217L,progress=FALSE,estimate_evidence=FALSE,relabel=FALSE)
    times <- replicate(5L,system.time(invisible(run()))[["elapsed"]])
    print(data.frame(n,directed,G,seconds=median(times)))
  }
} else if (identical(args,"small-blocks")) {
  for (n in c(328L,640L,1024L)) for (directed in if (n==1024L) TRUE else c(FALSE,TRUE)) {
    G <- if (n==328L) 48L else 80L
    start <- rep_len(seq_len(G)-1L,n)
    density <- switch(as.character(n), "328"=.43, "640"=8/n,
                      "1024"=ifelse(outer(start,start,"=="),.40,.01))
    draws <- if (n==1024L) 100L else n
    burnin <- if (n==1024L) 20L else 100L
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<density),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,init=list(start),iterations=draws,burnin=burnin,
                               seed=217L,progress=FALSE,estimate_evidence=FALSE,relabel=FALSE)
    times <- replicate(5L,system.time(invisible(run()))[["elapsed"]])
    print(data.frame(n,directed,G,draws,burnin,seconds=median(times)))
  }
} else if (identical(args,"occupied-blocks")) {
  n <- 1000L
  G <- 12L
  start <- rep_len(seq_len(G)-1L,n)
  for (directed in c(FALSE, TRUE)) {
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<ifelse(outer(start,start,"=="),.058,.009)),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A, mode=if (directed) "directed" else "undirected")
    for (a0 in c(.7,1)) {
      run <- function() ClustSBM(graph,G,init=list(start),iterations=1000L,burnin=100L,
                                 a0=a0,seed=217L,progress=FALSE,estimate_evidence=FALSE,relabel=FALSE)
      times <- replicate(5L,system.time(invisible(run()))[["elapsed"]])
      print(data.frame(n,directed,G,a0,seconds=median(times)))
    }
  }
} else if (identical(args,"empty-candidates")) {
  for (directed in c(FALSE, TRUE)) for (G in c(24L, 65L)) {
    n <- 800L
    set.seed(193)
    A <- matrix(as.integer(runif(n*n) < 8/n), n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A, mode=if (directed) "directed" else "undirected")
    start <- rep_len(0:3,n)
    run <- function() ClustSBM(graph, G, init=list(start), iterations=800L, burnin=100L,
                               n_dirichlet=rep_len(c(.3,.7,1),G), seed=217L, progress=FALSE,
                               estimate_evidence=FALSE, relabel=FALSE)
    times <- replicate(5L, system.time(fit <- run())[["elapsed"]])
    print(data.frame(n, directed, G, seconds=median(times)))
  }
} else if (identical(args,"independent-evidence")) {
  for (directed in c(FALSE,TRUE)) {
    n <- 72L
    z <- rep_len(0:5,n)
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<ifelse(outer(z,z,"=="),.82,.018)),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    elapsed <- replicate(3L,system.time({
      invisible(capture.output(fit <- ClustSBM(graph,3:6,iterations=300L,burnin=250L,
                                                cores=2L,seed=217L,progress=FALSE)))
      stopifnot(all(is.finite(vapply(fit,"[[",numeric(1),"log_marginal_likelihood"))))
    })[["elapsed"]])
    print(data.frame(directed,seconds=median(elapsed)))
  }
} else if (identical(args,"small-neighborhoods")) {
  for (n in c(34L,48L,64L)) for (directed in c(FALSE,TRUE)) {
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<.43),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A, mode=if (directed) "directed" else "undirected")
    for (G in c(3L,6L,12L)) for (sampler in c("collapsed","uncollapsed")) {
      run <- function() {
        invisible(capture.output(ClustSBM(graph,G,init=list(rep_len(seq_len(G)-1L,n)),
            sampler=sampler,iterations=2000L,burnin=500L,chains=3L,seed=217L,
            relabel=FALSE,estimate_evidence=FALSE,progress=FALSE)))
      }
      elapsed <- replicate(7L,system.time(run())[["elapsed"]])
      print(data.frame(n,directed,G,sampler,seconds=median(elapsed)))
    }
  }
} else if (identical(args,"binary-blocks")) {
  for (n in c(34L,128L,640L)) for (directed in c(FALSE,TRUE)) {
    for (density in c(.03,.43)) {
      set.seed(193)
      A <- matrix(as.integer(runif(n*n)<density),n)
      if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
      diag(A) <- 0L
      z <- rep_len(0:1,n)
      run <- function() {
        graph <- BayesSBM:::prepare_network_cpp(A,directed)
        for (i in seq_len(3L)) {
          set.seed(217L+i)
          BayesSBM:::gibbs_cpp(graph,2L,2000L,z,c(1,.7),1,directed,500L)
        }
      }
      elapsed <- replicate(7L,system.time(run())[["elapsed"]])
      print(data.frame(n,directed,density,seconds=median(elapsed)))
    }
  }
} else if (identical(args,"adaptive-binary")) {
  for (n in c(10L,15L,16L)) for (directed in c(FALSE,TRUE)) {
    z <- rep_len(0:1,n)
    for (signal in c(FALSE,TRUE)) {
      set.seed(193)
      p <- if (signal) ifelse(outer(z,z,"=="),.8,.03) else .43
      A <- matrix(as.integer(runif(n*n)<p),n)
      if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
      diag(A) <- 0L
      graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
      fit <- function() {
        invisible(capture.output(out <- ClustSBM(graph,2L,init=list(z),n_dirichlet=c(1,.7),
            iterations=10000L,burnin=2000L,chains=10L,seed=217L,
            estimate_evidence=FALSE,progress=FALSE)))
        out
      }
      elapsed <- replicate(7L,system.time(for (i in seq_len(4L)) invisible(fit()))[["elapsed"]]/4)
      print(data.frame(n,directed,signal,seconds=median(elapsed)))
    }
  }
} else if (identical(args,"shared-prior-tables")) {
  for (n in c(13L,34L,640L)) for (directed in c(FALSE,TRUE)) {
    set.seed(193L)
    A <- matrix(as.integer(runif(n*n)<(if (n<96L) .2 else .08)),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- if (n==34L && !directed) igraph::make_graph("Zachary") else
      igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    small <- n==13L
    short <- n==34L
    args <- list(Y=graph,G=if (small) 2L else if (short) 2:20 else c(6L,8L,12L,16L),
                 iterations=if (small) 10000L else if (short) 64L else 100L,
                 burnin=if (small) 2000L else if (short) 16L else 50L,
                 chains=if (small) 10L else 1L,a0=if (n==640L) .7 else 1,
                 init=list(rep_len(0:1,n)),seed=217L,progress=FALSE,estimate_evidence=FALSE)
    elapsed <- replicate(7L,system.time(invisible(capture.output(do.call(ClustSBM,args))))[["elapsed"]])
    print(data.frame(n,directed,seconds=median(elapsed)))
  }
} else if (identical(args,"membership-counts")) {
  G <- 4L
  n <- 3200L
  set.seed(217L)
  for (stable in c(FALSE,TRUE)) {
    pivot <- if (stable) rep_len(0:3,n) else pmin(G-1L,rgeom(n,.78))
    draws <- replicate(1600L,{
      z <- pivot
      if (stable) {
        i <- sample.int(n,3L)
        z[i] <- sample.int(G,3L,replace=TRUE)-1L
      } else z <- pmin(G-1L,rgeom(n,.78))
      matrix(z,1L)
    },simplify=FALSE)
    align <- function() BayesSBM:::align_ecr_cpp(draws,pivot,G,list(0:3),TRUE)
    aligned <- align()
    eligible <- seq_along(draws)
    membership <- function() BayesSBM:::membership_frequencies_cpp(aligned,eligible,G)
    samples <- do.call(rbind,aligned)
    stopifnot(identical(membership(),vapply(0:3,function(g) colMeans(samples==g),numeric(n))))
    for (stage in c("align","membership")) {
      run <- if (stage=="align") align else membership
      times <- replicate(7L,{gc();system.time(for (i in 1:5) invisible(run()))[["elapsed"]]/5})
      print(data.frame(version=as.character(packageVersion("BayesSBM")),n,G,stable,stage,
                       median_seconds=median(times)),row.names=FALSE)
    }
  }
} else if (identical(args,"binary-summaries")) {
  n <- 10000L
  S <- 1200L
  set.seed(193)
  pivot <- rep_len(0:1,n)
  draws <- lapply(seq_len(S),function(j) {
    z <- pivot
    changes <- sample.int(n,n %/% 20L)
    z[changes] <- 1L-z[changes]
    if (j %% 2L) z <- 1L-z
    matrix(z,1L)
  })
  eligible <- seq_len(S)
  align <- function() BayesSBM:::align_ecr_cpp(draws,pivot,2L,list(0:1),TRUE)
  aligned <- align()
  membership <- function() BayesSBM:::membership_frequencies_cpp(aligned,eligible,2L)
  stopifnot(all(rowSums(membership())==1))
  for (stage in c("align","membership")) {
    run <- if (stage=="align") align else membership
    times <- replicate(7L, {gc();system.time(for (i in 1:5) invisible(run()))[["elapsed"]]/5})
    print(data.frame(version=as.character(packageVersion("BayesSBM")),n,S,stage,seconds=median(times)))
  }
} else if (identical(args,"combined-profiles")) {
  n <- 3200L
  set.seed(193)
  A <- Matrix::sparseMatrix(i=sample.int(n,8L*n,TRUE),j=sample.int(n,8L*n,TRUE),
                            x=1,dims=c(n,n))
  A@x[] <- 1
  Matrix::diag(A) <- 0
  A <- Matrix::drop0(A)
  for (storage in c("sparse","integer","double")) {
    X <- if (storage=="sparse") A else as.matrix(A)
    if (storage=="integer") storage.mode(X) <- "integer"
    run <- function() BayesSBM:::.full_profiles(X,TRUE,new.env(parent=emptyenv()))
    expected <- 2*sum(A)
    times <- replicate(7L, {
      gc()
      system.time(stopifnot(sum(run())==expected))[["elapsed"]]
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),n,storage,seconds=median(times)))
  }
} else if (identical(args,"posterior-relabelling")) {
  for (K in c(6L,20L,48L)) for (directed in c(FALSE,TRUE)) {
    n <- 64L
    set.seed(125)
    A <- matrix(as.integer(runif(n*n)<.12),n,n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    for (method in c("collapsed","uncollapsed")) {
      fit <- function(relabel) {
        invisible(capture.output(out <- ClustSBM(graph,K,iterations=1000L,burnin=200L,
            init=list(rep_len(seq_len(K)-1L,n)),sampler=method,seed=217L,
            estimate_evidence=FALSE,relabel=relabel,progress=FALSE)))
        out
      }
      raw <- fit(FALSE)
      align <- function() {
        z <- BayesSBM:::.align_ecr(raw$clusterList,raw$membership,rep(1,K),!is.null(raw$parameters))
        if (is.null(raw$parameters)) return(z)
        list(z,BayesSBM:::align_parameters_cpp(raw$parameters,attr(z,"permutation")))
      }
      alignment <- replicate(7L,system.time(for (i in seq_len(20L)) invisible(align()))[["elapsed"]]/20)
      total <- replicate(7L,system.time(invisible(fit(TRUE)))[["elapsed"]])
      print(data.frame(K,directed,method,alignment_seconds=median(alignment),fit_seconds=median(total)))
    }
  }
} else if (identical(args,"lower-chains")) {
  graph <- igraph::make_ring(18L,directed=TRUE)
  for (sampler in c("collapsed","uncollapsed")) {
    run <- function() {
      invisible(capture.output(out <- ClustSBM(graph,12:2,seed=217L,init="RANDOM",n0=.3,a0=1,
          iterations=1000L,burnin=2000L,chains=3L,sampler=sampler,progress=FALSE)))
      out
    }
    ref <- run()
    rng <- .Random.seed
    fields <- c("clusterList","lps","chain_modes","log_marginal_likelihood","parameters")
    timings <- replicate(7L,{
      elapsed <- system.time(result <- run())[["elapsed"]]
      stopifnot(identical(lapply(result,"[",fields),lapply(ref,"[",fields)),identical(rng,.Random.seed))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),sampler,
                     median_seconds=median(timings)),row.names=FALSE)
  }
} else if (identical(args,"empty-evidence")) {
  for (scenario in c("sparse occupancy","large graph","repeated frequencies")) {
    n <- if (scenario=="large graph") 3000L else 80L
    G <- if (scenario=="sparse occupancy") 40L else 16L
    S <- if (scenario=="repeated frequencies") 12000L else 4000L
    set.seed(91L)
    sample_partition <- function(i) {
      occupied <- sample.int(if (scenario=="sparse occupancy") 4L else G-1L,1L)
      labels <- sample.int(G,occupied)-1L
      matrix(labels[sample.int(occupied,n,replace=TRUE)],nrow=1L)
    }
    draws <- if (scenario=="repeated frequencies") rep(lapply(1:10,sample_partition),each=S/10L) else
      lapply(seq_len(S),sample_partition)
    counts <- integer(G)
    for (z in draws) {
      present <- unique(as.integer(z))+1L
      counts[present] <- counts[present]+1L
    }
    fit <- list(clusterList=draws,empty=S-counts)
    graph <- list(A=Matrix::sparseMatrix(i=integer(),j=integer(),dims=c(n,n)),directed=TRUE)
    run <- function(sample) BayesSBM:::.model_evidence(sample,graph,rep(1,G),1,91)
    stopifnot(identical(run(fit),run(list(clusterList=draws))))
    seconds <- replicate(7L,system.time(for (i in seq_len(15L)) run(fit))[["elapsed"]]/15)
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"mini-batch-initialization")) {
  for (directed in c(FALSE,TRUE)) {
    set.seed(87)
    G <- if (directed) 4L else 3L
    classes <- sample(rep_len(seq_len(G),1001L))
    blocks <- matrix(0L,G,G)
    if (directed) blocks[cbind(seq_len(G),c(2:G,1L))] <- 1L
    else blocks[1,2] <- blocks[2,1] <- 1L
    graph <- igraph::graph_from_adjacency_matrix(blocks[classes,classes],
                               mode=if (directed) "directed" else "undirected")
    elapsed <- system.time(fit <- ClustSBM(graph,G,iterations=1001L,burnin=100L,seed=1L,
          nb_rep_init=if (directed) 2L else 10L,estimate_evidence=FALSE,progress=FALSE))[["elapsed"]]
    stopifnot(length(fit$lps)==1001L)
    print(data.frame(version=as.character(packageVersion("BayesSBM")),directed,
                     seconds=elapsed),row.names=FALSE)
  }
} else if (identical(args,"initialization-columns")) {
  for (scenario in c("core","bipartite")) {
    n <- if (scenario=="core") 800L else 480L
    A <- matrix(0L,n,n)
    set.seed(102)
    if (scenario=="core") {
      idx <- sample.int(n,32L)
      A[idx,idx] <- rbinom(length(idx)^2,1,.1)
      A[lower.tri(A)] <- t(A)[lower.tri(A)]
    } else {
      idx <- seq_len(n%/%2L)
      A[idx,idx+n%/%2L] <- rbinom(length(idx)^2,1,.03)
    }
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (scenario=="core") "undirected" else "directed")
    run <- function() ClustSBM(graph,6L,iterations=1000L,burnin=2000L,chains=3L,seed=217L,
                               progress=FALSE,estimate_evidence=FALSE)
    reference <- run()
    rng <- .Random.seed
    seconds <- replicate(3L,{
      elapsed <- system.time(result <- run())[["elapsed"]]
      stopifnot(identical(result$clusterList,reference$clusterList),identical(result$lps,reference$lps),
                identical(result$chain_modes,reference$chain_modes),identical(.Random.seed,rng))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"medium-networks")) {
  for (directed in c(FALSE,TRUE)) {
    n <- 900L
    G <- 6L
    z <- rep_len(seq_len(G)-1L,n)
    set.seed(217)
    A <- matrix(as.integer(runif(n*n)<ifelse(outer(z,z,"=="),.11,.1)),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,init=list(z),n0=1,a0=1,iterations=1000L,burnin=2000L,
        seed=44L,progress=FALSE,estimate_evidence=FALSE)
    result <- run()
    rng <- .Random.seed
    seconds <- replicate(5L,{
      elapsed <- system.time(repeated <- run())[["elapsed"]]
      stopifnot(identical(result$clusterList,repeated$clusterList),
                identical(result$lps,repeated$lps),identical(.Random.seed,rng))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),directed,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args[1],"recurring-partitions")) {
  iterations <- if (length(args)>=2L) as.integer(args[2L]) else 1000L
  chains <- if (length(args)>=3L) as.integer(args[3L]) else 3L
  for (directed in c(FALSE,TRUE)) {
    set.seed(141)
    G <- 6L
    m <- 32L
    core <- rep(0:(G-1L),each=m)
    z <- c(core,rep_len(0:1,6L))
    A <- matrix(0L,length(z),length(z))
    block <- matrix(as.integer(runif(m*m)<.65),m)
    if (!directed) block[lower.tri(block)] <- t(block)[lower.tri(block)]
    diag(block) <- 0L
    for (g in seq_len(G)-1L) {
      idx <- which(core==g)
      A[idx,idx] <- block
    }
    for (j in length(core)+seq_len(6L)) {
      inc <- sample.int(m,8L)
      out <- if (directed) sample.int(m,8L) else inc
      A[c(inc,m+inc),j] <- 1L
      A[j,c(out,m+out)] <- 1L
    }
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,sampler="collapsed",init=list(z),iterations=iterations,
        burnin=2000L,chains=chains,seed=217L,progress=FALSE,estimate_evidence=FALSE)
    reference <- run()
    rng <- .Random.seed
    seconds <- replicate(9L,{
      elapsed <- system.time(result <- run())[["elapsed"]]
      stopifnot(identical(result$clusterList,reference$clusterList),
                identical(result$lps,reference$lps),identical(.Random.seed,rng))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),directed,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (length(args)==1L && args %in% c("recurring-labels","adaptive-gamma")) {
  scenarios <- if (args=="adaptive-gamma")
    c("weak signal","planted signal","half-integer prior","fractional prior","stable","with evidence")
  else c("two ambiguous","eight ambiguous","weak signal","isolates")
  for (scenario in scenarios) for (directed in c(TRUE,FALSE)) {
    n <- if (scenario=="isolates") 64L else 640L
    G <- switch(scenario,isolates=2L,`with evidence`=6L,16L)
    a0 <- switch(scenario,`half-integer prior`=.5,`fractional prior`=.7,1)
    z <- rep_len(seq_len(G)-1L,n)
    set.seed(193)
    p <- ifelse(outer(z,z,"=="),.60,.002)
    if (scenario %in% c("weak signal","half-integer prior","fractional prior","with evidence")) p[] <- .08
    if (scenario=="planted signal") p <- ifelse(outer(z,z,"=="),.14,.06)
    if (scenario=="stable") p <- ifelse(outer(z,z,"=="),.55,.006)
    if (scenario=="isolates") {
      p[] <- 0
      p[1:24,1:24] <- .25
    }
    if (scenario %in% c("two ambiguous","eight ambiguous")) {
      i <- sample.int(n,if (scenario=="two ambiguous") 2L else 8L)
      p[i,] <- p[,i] <- .04
    }
    A <- matrix(as.integer(runif(n*n)<p),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    sampler <- if (scenario=="isolates") "uncollapsed" else "collapsed"
    run <- function() ClustSBM(graph,G,init=list(z),sampler=sampler,a0=a0,iterations=1000L,
        burnin=200L,seed=217L,progress=FALSE,estimate_evidence=scenario=="with evidence")
    reference <- run()
    rng <- .Random.seed
    seconds <- replicate(7L,{
      elapsed <- system.time(result <- run())[["elapsed"]]
      stopifnot(identical(result$clusterList,reference$clusterList),identical(result$lps,reference$lps),
                identical(result$parameters,reference$parameters),
                identical(result$log_marginal_likelihood,reference$log_marginal_likelihood),identical(.Random.seed,rng))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,directed,sampler,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"refit-initialization")) {
  for (directed in c(TRUE,FALSE)) {
    n <- 640L
    G <- 6L
    z <- rep_len(seq_len(G)-1L,n)
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<.08),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    g <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    recent <- get0(".recent_kmeans",asNamespace("BayesSBM"),inherits=FALSE)
    for (scenario in c("cold","repeat","changed priors")) {
      elapsed <- replicate(3L,{
        if (scenario=="cold" && !is.null(recent)) recent$bank <- NULL
        a <- if (scenario=="changed priors") .7 else 1
        n0 <- if (scenario=="changed priors") 1.3 else 1
        system.time(invisible(capture.output(fit <- ClustSBM(g,G,init=list(z),a0=a,n0=n0,
            iterations=1000L,burnin=200L,seed=217L,progress=FALSE))))[["elapsed"]]
      })
      print(data.frame(version=as.character(packageVersion("BayesSBM")),directed,scenario,
                       median_seconds=median(elapsed)),row.names=FALSE)
    }
  }
} else if (identical(args,"posterior-scores")) {
  set.seed(140)
  n <- 256L
  S <- 4096L
  G <- 6L
  planted <- rep(0:1,each=n/2L)
  A <- matrix(as.integer(runif(n*n)<ifelse(outer(planted,planted,"=="),.065,.035)),n)
  diag(A) <- 0L
  labels <- sample.int(G,n,TRUE)-1L
  for (scenario in c("four varying nodes","one update per draw","all nodes resampled")) {
    draws <- matrix(labels,S,n,byrow=TRUE)
    if (scenario=="four varying nodes") {
      draws[,1:4] <- sample.int(G,4L*S,TRUE)-1L
    } else if (scenario=="one update per draw") {
      for (i in 2:S) {
        draws[i,] <- draws[i-1L,]
        draws[i,sample.int(n,1L)] <- sample.int(G,1L)-1L
      }
    } else draws[] <- sample.int(G,n*S,TRUE)-1L
    run <- function(z) BayesSBM:::log_posterior_cpp(A,G,z,seq_len(G)/3,.7,TRUE)
    scores <- run(draws)
    idx <- c(1L,129L,S)
    stopifnot(identical(scores[idx],vapply(idx,function(i) run(draws[i,,drop=FALSE]),numeric(1))))
    seconds <- replicate(9L,system.time(for (i in 1:12) run(draws))[["elapsed"]]/12)
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"small-graphs")) {
  for (n in c(6L,8L,10L)) for (directed in c(FALSE,TRUE)) {
    set.seed(87L)
    z <- rep_len(0:2,n)
    A <- matrix(as.integer(runif(n*n)<ifelse(outer(z,z,"=="),.68,.04)),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() invisible(capture.output(fit <- ClustSBM(graph,3L,init=list(z),iterations=10000L,
        burnin=2000L,seed=217L,progress=FALSE)))
    run()
    seconds <- replicate(9L,system.time(for (i in seq_len(15L)) run())[["elapsed"]]/15)
    print(data.frame(version=as.character(packageVersion("BayesSBM")),n,directed,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"sparse-binary")) {
  n <- 1600L
  start <- rep_len(0:1,n)
  for (directed in c(FALSE,TRUE)) {
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<12/n),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    for (method in c("collapsed","uncollapsed")) {
      run <- function() suppressWarnings(ClustSBM(graph,2L,init=list(start),sampler=method,
                              iterations=1000L,burnin=2000L,seed=217L,progress=FALSE,
                              relabel=FALSE,estimate_evidence=FALSE))
      invisible(run())
      elapsed <- replicate(5L,{gc();system.time(invisible(run()))[["elapsed"]]})
      print(data.frame(n,directed,method,seconds=median(elapsed)))
    }
  }
} else if (identical(args,"dense-starts")) {
  n <- 1600L
  G <- 4L
  z <- rep_len(0:(G-1L),n)
  for (directed in c(FALSE,TRUE)) {
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<ifelse(outer(z,z,"=="),.8,.24)),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    for (chains in c(1L,5L)) {
      run <- function() suppressWarnings(ClustSBM(A,G,init=list(z),chains=chains,iterations=1000L,
                              burnin=2000L,seed=217L,cores=1L,progress=FALSE,relabel=FALSE,estimate_evidence=FALSE))
      invisible(run())
      times <- replicate(5L,{gc(); system.time(invisible(run()))[["elapsed"]]})
      print(data.frame(n,G,directed,chains,seconds=median(times)))
    }
  }
} else if (identical(args[1],"dense-predictions")) {
  n0 <- if (length(args)>1L) as.numeric(args[2L]) else 1
  n <- 320L
  G <- 8L
  start <- rep_len(seq_len(G)-1L,n)
  for (directed in c(FALSE,TRUE)) for (density in c(.02,.45,.93)) {
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<density),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,sampler="collapsed",init=list(start),iterations=1000L,
                               burnin=200L,n0=n0,a0=1,seed=217L,relabel=FALSE,
                               estimate_evidence=FALSE,progress=FALSE)
    invisible(run())
    times <- replicate(5L,{gc(); system.time(invisible(run()))[["elapsed"]]})
    print(data.frame(n,G,directed,density,n0,seconds=median(times)))
  }
} else if (identical(args,"quiet-uncollapsed")) {
  for (scenario in c("sparse","balanced","diffuse")) for (directed in c(FALSE,TRUE)) {
    n <- switch(scenario,sparse=3000L,balanced=1200L,diffuse=320L)
    G <- if (scenario=="diffuse") 12L else 4L
    start <- if (scenario=="sparse") integer(n) else rep_len(seq_len(G)-1L,n)
    density <- switch(scenario,sparse=.5/n,balanced=ifelse(outer(start,start,"=="),.09,.0001),diffuse=.35)
    set.seed(193)
    A <- matrix(as.integer(runif(n*n)<density),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,sampler="uncollapsed",init=list(start),
                               iterations=if (scenario=="diffuse") 2000L else 5000L,burnin=200L,
                               n0=if (scenario=="sparse") .02 else 1,a0=1,seed=217L,
                               relabel=FALSE,estimate_evidence=FALSE,progress=FALSE)
    invisible(run())
    times <- replicate(7L,{gc(); system.time(invisible(run()))[["elapsed"]]})
    print(data.frame(scenario,n,G,directed,seconds=median(times)))
  }
} else if (identical(args,"allocation-odds")) {
  for (scenario in c("six clusters","twelve clusters","one cluster","weak signal","paired clusters")) {
    G <- switch(scenario,`six clusters`=6L,`twelve clusters`=12L,`one cluster`=1L,`weak signal`=6L,`paired clusters`=6L)
    n <- switch(scenario,`six clusters`=500L,`twelve clusters`=800L,`one cluster`=1000L,`weak signal`=300L,`paired clusters`=640L)
    z <- rep_len(seq_len(G)-1L,n)
    strong <- scenario %in% c("six clusters","twelve clusters")
    set.seed(217)
    p <- ifelse(outer(z,z,"=="),if (strong) .5 else .10,if (strong) .012 else .09)
    if (scenario=="paired clusters") {
      block <- matrix(.004,G,G)
      block[cbind(seq_len(G), c(2,1,4,3,6,5))] <- .55
      p <- block[z+1L,z+1L]
    }
    A <- matrix(as.integer(runif(n*n)<p),n)
    directed <- scenario!="six clusters"
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    run <- function() ClustSBM(graph,G,sampler="uncollapsed",init=list(z),iterations=1000L,
        burnin=2000L,chains=3L,seed=217L,progress=FALSE,estimate_evidence=FALSE)
    reference <- run()
    rng <- .Random.seed
    seconds <- replicate(5L,{
      elapsed <- system.time(result <- run())[["elapsed"]]
      stopifnot(identical(result$clusterList,reference$clusterList),
                identical(result$parameters,reference$parameters),identical(result$lps,reference$lps),
                identical(rng,.Random.seed))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"binary-evidence")) {
  for (scenario in c("undirected ties","directed ties","stable partition")) {
    if (scenario=="stable partition") {
      set.seed(259)
      n <- 1000L
      z <- rep_len(0:1,n)
      A <- matrix(runif(n*n)<ifelse(outer(z,z,"=="),.09,.001),n)
      A[lower.tri(A)] <- t(A)[lower.tri(A)]
      diag(A) <- 0L
      graph <- igraph::graph_from_adjacency_matrix(A,mode="undirected")
      settings <- list(init=list(z),iterations=2000L,burnin=200L,seed=91L)
    } else {
      set.seed(192)
      graph <- igraph::sample_gnp(16L,.44,directed=scenario=="directed ties")
      settings <- list(init="RANDOM",a0=5,n0=20,iterations=1000L,burnin=2000L,seed=21L)
    }
    run <- function() do.call(ClustSBM,c(list(Y=graph,G=2L,progress=FALSE),settings))
    invisible(capture.output(reference <- run()))
    rng <- .Random.seed
    seconds <- replicate(5L,{
      invisible(capture.output(elapsed <- system.time(result <- run())[["elapsed"]]))
      stopifnot(identical(result$clusterList,reference$clusterList),
                identical(result$log_marginal_likelihood,reference$log_marginal_likelihood),
                identical(rng,.Random.seed))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"repeated-profiles")) {
  for (scenario in c("star","blocks","zero-cuts","ordinary","karate")) {
    set.seed(6251)
    if (scenario=="blocks") {
      labels <- sample(rep_len(1:6,320L))
      adjacency <- outer(labels,labels,function(x,y) x%%6L+1L==y)
      graph <- igraph::graph_from_adjacency_matrix(adjacency*1L,mode="directed")
    } else {
      graph <- switch(scenario,star=igraph::make_star(500L,mode="undirected"),
                      `zero-cuts`=igraph::make_star(3500L,mode="out"),
                      ordinary=igraph::sample_gnp(160L,.14),karate=igraph::make_graph("Zachary"))
    }
    G <- switch(scenario,star=2L,blocks=6L,`zero-cuts`=c(3L,6L),ordinary=4L,karate=2:20)
    short <- scenario=="zero-cuts"
    run <- function() suppressWarnings(ClustSBM(graph,G,iterations=if (short) 25L else 1000L,
        burnin=if (short) 10L else 2000L,chains=if (scenario=="karate") 1L else 3L,
        seed=51L,estimate_evidence=scenario=="karate",progress=FALSE))
    invisible(capture.output(run()))
    seconds <- replicate(5L,{
      invisible(capture.output(elapsed <- system.time(run())[["elapsed"]]))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"sparse-input")) {
  n <- 10000L
  for (directed in c(FALSE,TRUE)) {
    set.seed(193)
    from <- sample.int(n,8L*n,TRUE)
    to <- sample.int(n,8L*n,TRUE)
    keep <- from!=to
    A <- Matrix::sparseMatrix(i=from[keep],j=to[keep],x=1,dims=c(n,n))
    if (!directed) A <- A+Matrix::t(A)
    A@x[] <- 1
    run <- function() suppressWarnings(ClustSBM(A,G=2L,init=list(rep_len(0:1,n)),
        iterations=10L,burnin=2L,seed=217L,progress=FALSE,relabel=FALSE,estimate_evidence=FALSE))
    reference <- run()
    rng <- .Random.seed
    times <- replicate(7L, {
      gc()
      secs <- system.time(result <- run())[["elapsed"]]
      stopifnot(identical(result$clusterList,reference$clusterList),
                identical(result$lps,reference$lps),identical(.Random.seed,rng),
                igraph::is_directed(result$graph)==directed)
      secs
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),n,directed,seconds=median(times)))
  }
} else if (identical(args,"graph-setup")) {
  for (scenario in c("dense","sparse","nearly-complete")) {
    set.seed(8765)
    n <- if (scenario=="sparse") 3500L else 850L
    if (scenario=="sparse") {
      graph <- igraph::sample_gnp(n,.013)
    } else {
      p <- if (scenario=="dense") .4 else .997
      A <- matrix(as.integer(runif(n*n)<p),n)
      A[lower.tri(A)] <- t(A)[lower.tri(A)]
      diag(A) <- 0L
      graph <- igraph::graph_from_adjacency_matrix(A,mode="undirected")
    }
    start <- rep_len(0:1,n)
    run <- function() suppressWarnings(ClustSBM(graph,G=2L,init=list(start),iterations=12L,
        burnin=4L,chains=10L,seed=502L,progress=FALSE,estimate_evidence=FALSE))
    reference <- run()
    rng <- .Random.seed
    seconds <- replicate(5L, {
      timing <- system.time(result <- run())
      stopifnot(identical(result$clusterList,reference$clusterList),
                identical(result$lps,reference$lps),identical(result$chain_modes,reference$chain_modes),
                identical(.Random.seed,rng))
      timing[["elapsed"]]
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,n,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"prior-shapes")) {
  for (scenario in c("ordinary","dense","concentrated")) for (directed in c(FALSE,TRUE)) {
    n <- if (scenario=="dense") 100L else 128L
    G <- if (scenario=="concentrated") 4L else 6L
    a0 <- if (scenario=="concentrated") 1e12+.375 else 1
    n0 <- if (scenario=="concentrated") 3.1 else 1
    set.seed(193)
    p <- if (scenario=="dense") .998 else .09
    A <- matrix(as.integer(runif(n*n)<p),n)
    if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    start <- rep_len(0:(G-1L),n)
    seconds <- replicate(3L,system.time(ClustSBM(graph,G,init=list(start),a0=a0,n0=n0,
        iterations=1000L,burnin=2000L,seed=21L,chains=3L,progress=FALSE,
        estimate_evidence=FALSE))[["elapsed"]])
    print(data.frame(version=as.character(packageVersion("BayesSBM")),scenario,directed,G,a0,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (identical(args,"beta-rows")) {
  for (network in c("Karate","undirected","directed")) {
    if (network=="Karate") {
      graph <- igraph::make_graph("Zachary")
      settings <- list(G=2:20)
    } else {
      n <- 128L
      k <- 12L
      z <- rep_len(0:(k-1L),n)
      set.seed(193)
      A <- matrix(as.integer(runif(n*n)<.45),n)
      if (network=="undirected") A[lower.tri(A)] <- t(A)[lower.tri(A)]
      diag(A) <- 0L
      graph <- igraph::graph_from_adjacency_matrix(A,mode=network)
      settings <- list(G=k,init=list(z),n0=3.1,a0=.7)
    }
    settings <- c(list(Y=graph,chains=3L,progress=FALSE),settings)
    seconds <- replicate(3L, {
      invisible(capture.output(elapsed <- system.time(do.call(ClustSBM,settings))[["elapsed"]]))
      elapsed
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),network,
                     median_seconds=median(seconds)),row.names=FALSE)
  }
} else if (length(args)==1L && args %in% c("leaves","two-edges","dense")) {
  # Time the public sampler and ECR with fixed graphs, starts and seeds.
  dense <- args=="dense"
  n <- if (dense) 1024L else 640L
  G <- 12L
  start <- rep_len(seq_len(G)-1L,n)
  set.seed(15)
  if (dense) {
    p <- ifelse(outer(start,start,"=="),.47,.44)
    A <- matrix(as.integer(runif(n*n)<p),n)
  } else {
    hubs <- seq_len(32L)
    leaves <- 33:n
    A <- matrix(0L,n,n)
    A[hubs,hubs] <- as.integer(runif(length(hubs)^2)<.3)
    first <- sample(hubs,length(leaves),replace=TRUE)
    A[cbind(leaves,first)] <- 1L
    if (args=="two-edges") {
      offset <- sample.int(length(hubs)-1L,length(leaves),replace=TRUE)
      second <- hubs[1L+(first-1L+offset)%%length(hubs)]
      A[cbind(second,leaves)] <- 1L
    }
  }
  diag(A) <- 0L
  for (directed in c(FALSE,TRUE)) {
    undirected <- if (dense) "upper" else "max"
    g <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else undirected)
    for (sampler in c("collapsed","uncollapsed")) {
      run <- function() suppressWarnings(ClustSBM(g,G,init=list(start),iterations=400L,
          burnin=100L,seed=98L,sampler=sampler,progress=FALSE,estimate_evidence=FALSE))
      invisible(capture.output(reference <- run()))
      rng <- .Random.seed
      seconds <- replicate(5L, {
        invisible(capture.output(elapsed <- system.time(fit <- run())[["elapsed"]]))
        stopifnot(identical(fit$clusterList,reference$clusterList),
                  identical(fit$lps,reference$lps),identical(fit$parameters,reference$parameters),
                  identical(.Random.seed,rng))
        elapsed
      })
      print(data.frame(version=as.character(packageVersion("BayesSBM")),directed=directed,
                       sampler=sampler,median_seconds=median(seconds)),row.names=FALSE)
    }
  }
} else if (identical(args,"isolates")) {
  n <- 512L
  G <- 12L
  for (network in c("11 arcs","11 missing edges")) {
    directed <- network=="11 arcs"
    A <- matrix(as.integer(!directed),n,n)
    diag(A) <- 0L
    pairs <- cbind(1:11,2:12)
    A[pairs] <- as.integer(directed)
    if (!directed) A[pairs[,2:1]] <- 0L
    graph <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "undirected")
    for (sampler in c("collapsed","uncollapsed")) {
      seconds <- replicate(3L,system.time(ClustSBM(graph,G,init=list(rep_len(0:(G-1L),n)),
          n0=8,seed=98L,iterations=1000L,burnin=2000L,chains=3L,sampler=sampler,
          cores=1L,progress=FALSE,estimate_evidence=FALSE))[["elapsed"]])
      print(data.frame(version=as.character(packageVersion("BayesSBM")),network,sampler,
                       median_seconds=median(seconds)),row.names=FALSE)
    }
  }
} else if (identical(args,"extreme-density")) {
  n <- 1024L
  for (p in c(.0001,.999,1)) for (directed in c(FALSE,TRUE)) {
    G <- if (p==.999) 2L else 6L
    start <- rep_len(seq_len(G)-1L,n)
    set.seed(193)
    A <- matrix(as.double(runif(n*n)<p),n)
    diag(A) <- 0
    g <- igraph::graph_from_adjacency_matrix(A,mode=if (directed) "directed" else "upper")
    run <- function() suppressWarnings(ClustSBM(g,G,init=list(start),n0=8,seed=98L,iterations=1000L,
        burnin=2000L,chains=1L,cores=1L,progress=FALSE,estimate_evidence=FALSE))
    reference <- run()
    rng <- .Random.seed
    elapsed <- replicate(3L, {
      timing <- system.time(fit <- run())[["elapsed"]]
      stopifnot(identical(fit$clusterList,reference$clusterList),identical(fit$lps,reference$lps),
                identical(.Random.seed,rng))
      timing
    })
    print(data.frame(version=as.character(packageVersion("BayesSBM")),edge_probability=p,
                     directed=directed,G=G,median_seconds=median(elapsed)),row.names=FALSE)
  }
} else if (identical(args, "sim01")) {
  # The driver discards 2,000 sweeps and passes raw allocations to its own
  # estimators. With a fixed seed, shorter chains are prefixes of the longest.
  source("undirected.R")
  retained <- c(10000L, 5000L, 2000L, 1000L)
  lambdas <- seq(0.3, 0.9, 0.1)
  labels <- as.matrix(expand.grid(rep(list(0:1), 10)))
  for (i in seq_along(lambdas)) {
    mu <- matrix(0.01, 2, 2)
    diag(mu) <- lambdas[i]
    for (seed in seq_len(20L)) {
      set.seed(i * 20L + seed)
      repeat {
        graph <- fastGenerateSBM(10, c(0.5, 0.5), mu, directed = TRUE)$graph
        if (igraph::ecount(graph) > 2L) break
      }
      ref <- gibbs_sampler(graph, 2, init = "KMEANS", max_iterations = 12000, seed = seed)
      A <- igraph::as_adjacency_matrix(graph, sparse = FALSE)
      scores <- BayesSBM:::log_posterior_cpp(A, 2L, labels, c(1, 1), 1, TRUE)
      log_evidence <- max(scores) + log(sum(exp(scores - max(scores))))
      stopifnot(abs(log_evidence - log_true_marglik(graph, G = 2)) < 1e-10)
      for (draws in retained) {
        fit <- ClustSBM(graph, 2, init = "KMEANS", iterations = draws,
                        burnin = 2000L, seed = seed, relabel = FALSE, estimate_evidence = FALSE,
                        sampler = "uncollapsed")
        keep <- 2000L + seq_len(draws)
        stopifnot(identical(ref$clusterList[keep], fit$clusterList),
                  isTRUE(all.equal(ref$lps[keep], fit$lps, tolerance = 1e-12)))
      }
    }
    message("Passed 80 fits at lambda = ", lambdas[i])
  }
} else if (identical(args, "samplers")) {
  source("undirected.R")
  labels <- as.matrix(expand.grid(rep(list(0:1), 10)))
  pairs <- combn(10, 2)
  together <- function(z) z[,pairs[1,]] == z[,pairs[2,]]
  events <- together(labels)
  methods <- c("uncollapsed", "collapsed")
  lambdas <- seq(.3, .9, .1)
  design <- expand.grid(seed=1:20, i=seq_along(lambdas), directed=c(FALSE,TRUE))
  compare <- function(seed, i, directed) {
    mu <- matrix(.01, 2, 2)
    diag(mu) <- lambdas[i]
    set.seed(i*20L + seed)
    repeat {
      g <- fastGenerateSBM(10, c(.5,.5), mu, directed=directed)$graph
      if (igraph::ecount(g) * (if (directed) 1L else 2L) > 2L) break
    }
    lp <- unlist(compute_Gibbs_lps_full(g,n=10,G=2,clusterMat=t(labels))[[2]])
    w <- exp(lp-max(lp))
    truth <- max(lp) + log(sum(w))
    pair_truth <- colSums(events * (w/sum(w)))
    do.call(rbind, lapply(methods, function(method) {
      fit <- ClustSBM(g, 2, init="KMEANS", seed=seed, iterations=1000,
                      burnin=2000, relabel=FALSE, sampler=method)
      z <- do.call(rbind,fit$clusterList)
      stopifnot(isTRUE(all.equal(fit$lps, lp[1L+drop(z %*% 2^(0:9))], tolerance=1e-12)))
      logZ <- fit$log_marginal_likelihood
      data.frame(graph=if (directed) "directed" else "undirected",
                 lambda=lambdas[i], replicate=seed, method=method, exact_logZ=truth,
                 logZ=logZ, abs_logZ=abs(logZ-truth),
                 pair_mse=mean((colMeans(together(z))-pair_truth)^2),
                 empty=sum(rowSums(z) %in% c(0,10)))
    }))
  }
  results <- do.call(rbind,Map(compare, design$seed, design$i, design$directed))
  write.csv(results,"data/sim01_sampler_comparison.csv",row.names=FALSE)
  print(aggregate(abs_logZ ~ graph+method, results, mean))
  print(aggregate(pair_mse ~ graph+method, results, function(x) sqrt(mean(x))))

  club <- igraph::make_graph("Zachary")
  karate <- function(seed, method) {
    gc()
    elapsed <- system.time(fit <- ClustSBM(club, 6, seed=seed, iterations=5000,
                           burnin=2000, sampler=method, estimate_evidence=FALSE))[["elapsed"]]
    occupied <- vapply(fit$clusterList,function(z) length(unique(as.integer(z))),integer(1))
    data.frame(seed, method, elapsed, ess_lp=as.numeric(coda::effectiveSize(fit$lps)),
               ess_occ=as.numeric(coda::effectiveSize(occupied)), mean_occ=mean(occupied))
  }
  times <- do.call(rbind,lapply(2025:2032,function(seed) {
    order <- if (seed %% 2L) rev(methods) else methods
    do.call(rbind,lapply(order,function(method) karate(seed,method)))
  }))
  write.csv(times,"data/karate_sampler_comparison.csv",row.names=FALSE)
  print(aggregate(cbind(elapsed,ess_lp,ess_occ) ~ method, times, median))
} else stop("Choose benchmark, prior-shapes, beta-rows, leaves, two-edges, dense, isolates, extreme-density, sim01, or samplers")
