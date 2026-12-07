library(BayesSBM)

# Compare both sides of the paper's cutoff with the reference algorithms.
# Few columns suffice for testing the threshold and keep package checks fast.
set.seed(2026)
profiles <- matrix(rnorm(1001L*5L),1001L,5L) + 10*(seq_len(1001L) %% 3L)
for (s in 41:42) {
  small <- profiles[1:1000,,drop=FALSE]
  set.seed(s)
  ref <- stats::kmeans(small,3,nstart=10)$cluster-1L
  set.seed(s)
  stopifnot(identical(BayesSBM:::.initial(small,3,"AUTO",10,s),ref))
  km <- ClusterR::MiniBatchKmeans(profiles,clusters=3,batch_size=1000,num_init=10,
                                  max_iters=1000,initializer="kmeans++",
                                  tol_optimal_init=1e-6,seed=s)
  ref <- suppressWarnings(ClusterR::predict_MBatchKMeans(profiles,km$centroids),
                          classes="lifecycle_warning_deprecated")
  ref <- as.integer(ref)-1L
  stopifnot(identical(BayesSBM:::.initial(profiles,3,"AUTO",10,s),ref))
}

# A default multi-chain fit must reproduce individually initialized Gibbs
# chains, with the original seed restored after each K-means start.
for (directed in c(FALSE,TRUE)) {
  set.seed(546L)
  g <- igraph::sample_gnp(20,0.3,directed=directed,loops=FALSE)
  A <- igraph::as_adjacency_matrix(g,sparse=FALSE)
  args <- list(Y=g,G=3L,burnin=2L,iterations=9L,estimate_evidence=FALSE)
  seeds <- 21:23
  reference <- lapply(seeds,function(s) {
    set.seed(s)
    z <- stats::kmeans(cbind(A,t(A)),3,nstart=10)$cluster-1L
    do.call(ClustSBM,c(args,list(init=list(z),seed=s)))
  })
  fit <- do.call(ClustSBM,c(args,list(seed=seeds[1],chains=3L)))
  peaks <- vapply(reference,function(f) max(f$lps),numeric(1))
  stopifnot(identical(fit$chain_modes$max_lps,peaks),
            identical(fit$clusterList,reference[[which.max(peaks)]]$clusterList))
}

same <- matrix(0,8,2)
stopifnot(identical(BayesSBM:::.initial(same,3,"AUTO",10,2),
                    BayesSBM:::.initial(same,3,"HCLUST",10)))

# Independently compute k-means++ weights and mini-batch means using dense
# coordinate differences. Replay the random stream, including partial batches.
dense_minibatch <- function(x,G,starts,batch,limit) {
  n <- nrow(x)
  distances <- function(centers) vapply(seq_len(nrow(centers)),function(g)
    rowSums(sweep(x,2L,centers[g,],"-")^2),numeric(n))
  best <- Inf
  for (start in seq_len(starts)) {
    centers <- x[1L+floor(runif(1)*n),,drop=FALSE]
    while (nrow(centers)<G) {
      weight <- apply(distances(centers),1L,min)
      next_row <- which(cumsum(weight)>runif(1)*sum(weight))[1L]
      centers <- rbind(centers,x[next_row,,drop=FALSE])
    }
    count <- rep(1,G)
    totals <- centers
    batches <- 0L
    previous <- NULL
    while (batches<limit) {
      ord <- seq_len(n)
      for (i in n:2) {
        j <- 1L+floor(runif(1)*i)
        ord[c(i,j)] <- ord[c(j,i)]
      }
      for (first in seq(1L,n,by=batch)) {
        ids <- ord[first:min(first+batch-1L,n)]
        z <- max.col(-distances(centers)[ids,,drop=FALSE],ties.method="first")
        for (g in seq_len(G)) {
          totals[g,] <- totals[g,]+colSums(x[ids[z==g],,drop=FALSE])
          count[g] <- count[g]+sum(z==g)
        }
        centers <- totals/count
        batches <- batches+1L
        if (batches==limit) break
      }
      d <- distances(centers)
      labels <- max.col(-d,ties.method="first")-1L
      loss <- sum(d[cbind(seq_len(n),labels+1L)])
      if (loss<best) { best <- loss; winner <- labels }
      if (best==0) return(winner)
      if (identical(labels,previous)) break
      previous <- labels
    }
  }
  winner
}
set.seed(728)
x <- matrix(runif(42L*9L),42L,9L)
x[x<.68] <- 0
x[1:3,] <- 0
x[4,] <- x[5,]
p <- Matrix::t(methods::as(x,"dgCMatrix"))
for (s in 15:18) for (limit in c(1L,5L,23L)) {
  set.seed(s)
  ref <- dense_minibatch(x,4L,3L,8L,limit)
  endpoint <- .Random.seed
  set.seed(s)
  ans <- BayesSBM:::sparse_minibatch_cpp(p,4L,3L,8L,limit)
  stopifnot(identical(ans,ref),identical(.Random.seed,endpoint))
}

# A graph with three distinct profiles has an exact partition. Reproduce the
# public Gibbs draws from each backend's explicit start (label order can differ).
n <- 1001L
A <- Matrix::sparseMatrix(i=rep(1L,500L),j=2:501,x=1,dims=c(n,n))
for (directed in c(FALSE,TRUE)) {
  graph <- if (directed) A else A+Matrix::t(A)
  dense <- as.matrix(graph)
  profiles <- cbind(dense,t(dense))
  seed <- 51L
  km <- ClusterR::MiniBatchKmeans(profiles,clusters=3L,batch_size=1000L,
      num_init=1L,max_iters=1000L,initializer="kmeans++",tol_optimal_init=1e-6,seed=seed)
  z_dense <- as.integer(suppressWarnings(stats::predict(km,newdata=profiles),
                  classes="lifecycle_warning_deprecated"))-1L
  set.seed(seed)
  z_sparse <- BayesSBM:::sparse_minibatch_cpp(rbind(Matrix::t(graph),graph),3L,1L,1000L,1000L)
  stopifnot(identical(match(z_sparse,unique(z_sparse)),rep(1:3,c(1L,500L,500L))))
  fit <- function(input,init) suppressWarnings(ClustSBM(input,G=3L,init=init,seed=seed,
      nb_rep_init=1L,burnin=1L,iterations=3L,estimate_evidence=FALSE,progress=FALSE))
  for (input in list(graph,dense,igraph::graph_from_adjacency_matrix(graph,
                         mode=if (directed) "directed" else "undirected"))) {
    automatic <- fit(input,"AUTO")
    reference <- fit(input,list(if (is.matrix(input)) z_dense else z_sparse))
    stopifnot(identical(automatic$clusterList,reference$clusterList),
              identical(automatic$lps,reference$lps))
  }
}

# With too few profiles for k-means, the exact zero-distance Ward cut can
# also operate above the hclust size limit without building a distance matrix.
n <- 70000L
one_edge <- Matrix::sparseMatrix(i=1L,j=2L,x=1,dims=c(n,n))
cache <- new.env()
cache$limit <- 4L
z <- BayesSBM:::.initial(one_edge,4L,"AUTO",1L,5L,both=TRUE,cache=cache)
stopifnot(length(z)==n,length(unique(z))==4L,is.null(cache$tree))

# Compare both distance paths and cuts at ties, across the 64-bit word boundary.
set.seed(693)
for (density in c(0, .02, .45)) {
  A <- matrix(as.integer(runif(65^2) < density),65,65)
  diag(A) <- 0L
  for (both in c(FALSE,TRUE)) {
    X <- if (both) cbind(A,t(A)) else A
    distances <- stats::dist(X)
    tree <- stats::hclust(distances,"ward.D2")
    cache <- new.env(parent=emptyenv())
    cache$limit <- 64L
    stopifnot(identical(BayesSBM:::profile_distances_cpp(A,both),as.numeric(distances)),
              identical(BayesSBM:::.profile_count(A,both,cache),min(nrow(unique(X)),64L)))
    for (G in c(2L,5L,64L))
      stopifnot(identical(BayesSBM:::.initial(A,G,"HCLUST",1,both=both,cache=cache),
                          unname(stats::cutree(tree,G))-1L))
  }
}

# Automatic initialization uses Ward when there are too few distinct profiles.
# Serial and two-worker fits must agree even when G reaches the vertex count.
A <- matrix(0,12,12)
A[1L,2L] <- 1
args <- list(Y=A, G=c(1L,5L,12L,13L), chains=2L, iterations=10L, burnin=2L,
             estimate_evidence=FALSE, progress=FALSE)
serial <- suppressWarnings(do.call(ClustSBM,args))
rng <- .Random.seed
parallel_fit <- suppressWarnings(do.call(ClustSBM,c(args,list(cores=2L))))
fields <- c("clusterList","lps","chain_modes","selected_chain","membership_matrix")
stopifnot(identical(lapply(serial,"[",fields),lapply(parallel_fit,"[",fields)),
          identical(rng,.Random.seed))

# Interleaved repeated binary profiles, including rows equal on outgoing edges
# which differ on incoming edges. Check each zero-height cut against hclust
# and every random draw made by ordinary kmeans with one center per profile.
set.seed(918)
type <- sample(rep_len(1:5,53))
patterns <- matrix(0L,5,5)
patterns[cbind(c(1L,2L,3L,4L,5L),c(3L,3L,4L,5L,1L))] <- 1L
A <- patterns[type,type]
for (input in list(A,A==1L,Matrix::Matrix(A,sparse=TRUE))) for (both in c(FALSE,TRUE)) {
  X <- if (both) cbind(A,t(A)) else A
  distinct <- nrow(unique(X))
  cache <- new.env(parent=emptyenv())
  cache$limit <- nrow(A)-1L
  tree <- stats::hclust(stats::dist(X),"ward.D2")
  for (k in seq_len(nrow(A)-1L))
    stopifnot(identical(BayesSBM:::.initial(input,k,"HCLUST",1L,both=both,cache=cache),
                        unname(stats::cutree(tree,k))-1L))
  for (starts in c(1L,2L,10L)) for (s in 1:8) {
    set.seed(s)
    ref <- unname(stats::kmeans(X,distinct,nstart=starts)$cluster)-1L
    rng <- .Random.seed
    set.seed(s)
    z <- BayesSBM:::.initial(input,distinct,"KMEANS",starts,both=both,cache=cache)
    stopifnot(identical(z,ref),identical(.Random.seed,rng))
  }
}

# The dense submatrix shortcut only proves a lower bound. If the first
# columns agree, full profiles must still distinguish later outgoing edges.
late <- matrix(0L,128L,128L)
late[cbind(1:40,65:104)] <- 1L
cache <- new.env(parent=emptyenv())
cache$limit <- 10L
stopifnot(BayesSBM:::.profile_count(late,FALSE,cache)==10L,is.null(cache$classes))

# Zero outgoing and incoming feature columns can differ. Keep every vertex,
# including isolates, and compare the ordinary multi-start kmeans result and
# its RNG state against the full matrix on a miss and a reuse of the cache.
set.seed(102)
A <- matrix(0L,82L,82L)
A[2:36,29:64] <- rbinom(35L*36L,1,.2)
diag(A) <- 0L
dimnames(A) <- list(paste0("from",seq_len(nrow(A))),paste0("to",seq_len(ncol(A))))
for (input in list(A,A==1L,Matrix::Matrix(A,sparse=TRUE))) for (both in c(FALSE,TRUE)) {
  full <- if (both) cbind(A,t(A)) else A
  cache <- new.env(parent=emptyenv())
  cache$limit <- 6L
  cache$reuse_profiles <- TRUE
  for (starts in c(1L,3L)) for (G in c(2L,6L)) {
    set.seed(141L+G)
    ref <- stats::kmeans(full,G,nstart=starts)
    rng <- .Random.seed
    set.seed(141L+G)
    z <- BayesSBM:::.initial(input,G,"KMEANS",starts,both=both,cache=cache)
    stopifnot(identical(z,unname(ref$cluster)-1L),identical(.Random.seed,rng),
              nrow(cache$profiles)==nrow(full),ncol(cache$profiles)==sum(colSums(full)>0))
    set.seed(141L+G)
    projected <- stats::kmeans(cache$profiles,G,nstart=starts)
    stopifnot(identical(ref$withinss,projected$withinss),identical(ref$iter,projected$iter))
  }
}

# Zero-error and positive-error prefixes of the same mini-batch problem.
# The complete ClusterR fit supplies independently ordered reference labels.
set.seed(87L)
types <- sample(rep_len(1:4,1001L))
patterns <- matrix(0L,4L,4L)
patterns[cbind(c(1L,2L,2L,3L,3L),c(2L,1L,3L,2L,1L))] <- 1L
X <- cbind(patterns,t(patterns))[types,,drop=FALSE]
classes <- match(types,unique(types))-1L
for (s in c(1L,5L)) {
  fit <- ClusterR::MiniBatchKmeans(X,4L,batch_size=1000L,num_init=3L,max_iters=1000L,
                                   initializer="kmeans++",tol_optimal_init=1e-6,seed=s)
  expected <- as.integer(suppressWarnings(predict(fit,X),classes="lifecycle_warning_deprecated"))-1L
  endpoint <- .Random.seed
  stopifnot(identical(BayesSBM:::.mini_batch_start(X,4L,3L,s,classes,TRUE),expected),
            identical(BayesSBM:::.mini_batch_start(X,4L,3L,s,classes,FALSE),expected),
            identical(.Random.seed,endpoint))
}
# Full profiles retain fixed zero columns, direction, and vertex order.
x <- Matrix::sparseMatrix(i=c(1,2),j=c(4,3),x=1,dims=c(5,5))
cache <- new.env(parent=emptyenv())
cache$reuse_profiles <- TRUE
for (both in c(FALSE,TRUE,TRUE,FALSE)) {
  ref <- as.matrix(x)
  if (both) ref <- cbind(ref,t(ref))
  stopifnot(identical(BayesSBM:::.full_profiles(x,both,cache),ref))
}

# Seeded automatic refits may reuse labels, then always restart the Gibbs RNG.
# Use ordinary k-means as the independent reference for each changed input.
set.seed(934)
n <- 129L
A <- matrix(as.integer(runif(n*n)<.11),n)
diag(A) <- 0L
start_reference <- function(X,G,seed,starts=2L) {
  set.seed(seed)
  p <- cbind(as.matrix(X),t(as.matrix(X)))
  unname(stats::kmeans(p,G,nstart=starts)$cluster)-1L
}
start_auto <- function(X,G,seed,starts=2L) {
  cache <- new.env(parent=emptyenv())
  cache$limit <- G
  set.seed(seed)
  BayesSBM:::.initial(X,G,"AUTO",starts,seed,both=TRUE,cache=cache,reset_seed=TRUE)
}
ref <- start_reference(A,3L,127)
stopifnot(identical(start_auto(A,3L,127),ref))
bank <- BayesSBM:::.recent_kmeans$bank
stopifnot(length(bank$order)==1L)
sparse <- methods::as(Matrix::Matrix(A,sparse=TRUE),"dgCMatrix")
stopifnot(identical(start_auto(sparse,3L,127),ref),identical(bank,BayesSBM:::.recent_kmeans$bank))
for (g in 2:3) for (seed in c(128,129)) for (starts in 1:2)
  stopifnot(identical(start_auto(A,g,seed,starts),start_reference(A,g,seed,starts)))
A[1L,2L] <- 1L-A[1L,2L]
stopifnot(identical(start_auto(A,3L,127),start_reference(A,3L,127)),
          !identical(bank,BayesSBM:::.recent_kmeans$bank))
# A repeat with different priors still executes the sampler and restores the
# very same endpoint as a fit initialized explicitly from its reference labels.
fit <- function(init,a0,n0) ClustSBM(A,3L,init=init,a0=a0,n0=n0,nb_rep_init=2L,
    iterations=n,burnin=8L,estimate_evidence=FALSE,progress=FALSE,seed=127L)
for (a in c(.7,1)) {
  f <- fit("AUTO",a,2*a)
  rng <- .Random.seed
  expected <- fit(list(start_reference(A,3L,127)),a,2*a)
  stopifnot(identical(f$clusterList,expected$clusterList),identical(f$lps,expected$lps),
            identical(f$membership_matrix,expected$membership_matrix),identical(.Random.seed,rng))
}

# Compare the combined outgoing and incoming profiles with R's original
# matrix operations, including the names inherited from just one direction.
set.seed(879L)
A <- matrix(as.integer(runif(129L^2)<.07),129L)
A[1:10,] <- A[,20:40] <- 0L
diag(A) <- 0L
for (dn in list(NULL,list(letters[1L+(seq_len(129L)%%26L)],NULL),
                list(NULL,as.character(seq_len(129L))),
                list(paste0("from",seq_len(129L)),paste0("to",seq_len(129L))))) {
  dimnames(A) <- dn
  for (input in list(A,A==1L,A*1,methods::as(A,"dgCMatrix"))) {
    cache <- new.env(parent=emptyenv())
    sparse <- inherits(input,"dgCMatrix")
    for (trim in c(FALSE,TRUE)) {
      out <- if (trim) which(colSums(A)>0) else seq_len(nrow(A))
      incoming <- if (trim) which(rowSums(A)>0) else out
      right <- input[incoming,,drop=FALSE]
      ref <- as.matrix(cbind(input[,out,drop=FALSE],if (sparse) Matrix::t(right) else t(right)))
      storage.mode(ref) <- "double"
      actual <- if (trim) BayesSBM:::.kmeans_profiles(input,TRUE,cache) else BayesSBM:::.full_profiles(input,TRUE,cache)
      stopifnot(identical(actual,ref))
    }
    bits <- as.raw(A)
    sig <- packBits(c(bits,raw((-length(bits))%%8L)))
    stopifnot(identical(BayesSBM:::profile_signature_cpp(input),sig))
  }
}

# The column endpoints supply only a lower bound. Equal endpoints can
# conceal distinct middle entries. Explicit stored zeros do not supply edges.
n <- 129L
x <- Matrix::sparseMatrix(i=c(1L,4L,8L,1L,5L,8L,2L,4L,8L),
                          j=rep(c(2L,3L,6L),each=3L),
                          x=c(1,1,1,1,1,1,0,1,1),dims=c(n,n))
for (g in c(2L,16L)) for (both in c(FALSE,TRUE)) {
  cache <- new.env(parent=emptyenv())
  cache$limit <- g
  raw <- BayesSBM:::profile_classes_cpp(x,both,g)
  stopifnot(identical(BayesSBM:::.profile_count(x,both,cache),if (is.null(raw)) g else max(raw)+1L),
            identical(cache$classes,raw))
}
stopifnot(identical(BayesSBM:::profile_signature_cpp(x),BayesSBM:::profile_signature_cpp(as.matrix(x))))
empty <- matrix(0L,65L,65L,dimnames=list(setNames(as.character(1:65),65:1),NULL))
ref <- cbind(empty[,integer(),drop=FALSE],t(empty[integer(),,drop=FALSE]))
storage.mode(ref) <- "double"
stopifnot(identical(BayesSBM:::.kmeans_profiles(empty,TRUE,new.env()),ref))
