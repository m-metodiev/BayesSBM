library(BayesSBM)

# One directed arc on two vertices, with uniform priors and G = 2.
# Same-cluster allocations have prior mass 2/3 and likelihood 1/6.
# Different-cluster allocations have prior mass 1/3 and likelihood 1/4.
arc <- igraph::graph_from_edgelist(matrix(1:2,nrow=1),directed=TRUE)
exact <- (2/3)*(1/6)+(1/3)*(1/4)
z <- list(matrix(c(0L,0L),1),matrix(c(1L,1L),1),
          matrix(c(0L,1L),1),matrix(c(1L,0L),1))
# Interleave the exact posterior frequencies so both halves represent both
# partitions. Check the identity directly when its variance wins.
posterior <- list(clusterList=z[rep(c(1L,3L,2L,4L,1L,3L,2L),2L)])
net <- BayesSBM:::.network(arc)
step <- BayesSBM:::.model_evidence(posterior,net,c(1,1),1,2025)
p0 <- 4/14
stopifnot(isTRUE(all.equal(step$comparison$p0,p0)),
          isTRUE(all.equal(log(1/6)+log(1/3)-log(p0),log(exact))))
if (step$comparison$method=="Nobile")
  stopifnot(isTRUE(all.equal(log(1/6)+step$log_ratio,log(exact))))

# Nobile depends on presence per draw, including when several labels are
# empty together. Compression must preserve every label event and the ratio.
allocations <- lapply(list(c(2L,2L,2L,2L,2L,2L),c(0L,0L,3L,3L,3L,0L),
                           c(3L,2L,1L,0L,2L,3L)),matrix,nrow=1L)
full <- do.call(rbind,allocations)
compact <- BayesSBM:::occupied_labels_cpp(allocations,4L)
presence <- function(x) sapply(0:3,function(h) rowSums(x==h)>0)
counts <- colSums(!presence(full))
stopifnot(identical(dim(compact),c(3L,4L)),identical(presence(full),presence(compact)))
net <- BayesSBM:::.network(igraph::make_ring(6))
for (alpha in list(rep(1,4),c(.4,1,.4,2))) {
  step <- function(empty) BayesSBM:::.model_evidence(
    list(clusterList=allocations,empty=empty),net,alpha,1,7)
  stopifnot(identical(step(counts),step(NULL)))
}

# An always-empty cluster keeps the identity exact even if allocations and
# cluster sizes change between retained draws. Use the actual graph size.
changing <- lapply(list(c(0:2,2:0),c(0L,0L,0L,1L,1L,2L)),matrix,nrow=1L)
for (alpha in list(rep(1,4),c(1,2,1,.3))) {
  cached <- BayesSBM:::.model_evidence(list(clusterList=changing,empty=c(0L,0L,0L,2L)),
                                       net,alpha,1,7)
  direct <- BayesSBM:::.model_evidence(list(clusterList=changing),net,alpha,1,7)
  stopifnot(identical(cached,direct))
}

# Through the public sampler, evidence uses every retained draw even though
# the selected MAP and membership matrix use only draws with both clusters.
mixed <- ClustSBM(arc,2,n0=1,a0=1,iterations=200,burnin=20,seed=2025)
occupied <- vapply(mixed$clusterList,function(z) length(unique(as.integer(z))),integer(1))
stopifnot(any(occupied==1L),any(occupied==2L),
          identical(mixed$membership_draws,which(occupied==2L)))
p0 <- mean(occupied==1L)/2
cmp <- mixed$evidence_comparison
x <- (2L-occupied)/2
v <- stats::var(x)/(length(x)*mean(x)^2*(1-stats::ar(x,order.max=1)$partialacf[1])^2)
stopifnot(cmp$method=="Nobile",cmp$p0_log_variance<cmp$thames_log_variance,
          isTRUE(all.equal(cmp$p0_log_variance,v)),
          isTRUE(all.equal(mixed$log_marginal_likelihood,log(1/6)+log(1/3)-log(p0))))

# For two vertices the independent edge priors give only two likelihoods:
# the vertices share a group, or they are assigned to distinct groups.
n0 <- .5
same <- (n0+1)/(3*n0+1)
for (directed in c(FALSE,TRUE)) {
  edge <- igraph::graph_from_edgelist(matrix(1:2,nrow=1),directed=directed)
  p <- if (directed) same*(1/5)+(1-same)*(1/4) else 1/2
  fit <- ClustSBM(edge,3,n0=n0,a0=2,iterations=16000,
                       burnin=1000,seed=28)
  stopifnot(abs(fit$log_marginal_likelihood-log(p))<0.08)
  one <- ClustSBM(edge,1,a0=2,iterations=1, burnin=0)
  stopifnot(isTRUE(all.equal(one$log_marginal_likelihood,one$lps)),
            isTRUE(all.equal(one$lps,log(if (directed) 1/5 else 1/2))))
}

# An empty label in a one-vertex network is certain for every G > 1.
# Exchangeability makes the pooled Nobile ratio exact for each dimension.
g <- igraph::make_empty_graph(1)
fit <- ClustSBM(g,4,n0=.7,iterations=6, burnin=0)
stopifnot(abs(fit$log_marginal_likelihood)<1e-10,
          fit$evidence_comparison$method=="THAMES",
          fit$evidence_comparison$p0_log_variance==0,
          fit$evidence_comparison$thames_log_variance==0)
forward <- function(...) ClustSBM(g,1,...)
stopifnot(!any(c("a","b","n_dirichlet") %in% names(formals(ClustSBM))),
          inherits(try(forward(n_dirichlet=1),silent=TRUE),"try-error"),
          inherits(try(forward(n0=c(1,2)),silent=TRUE),"try-error"),
          inherits(try(forward(a=2),silent=TRUE),"try-error"),
          inherits(try(forward(b=2),silent=TRUE),"try-error"))
raw <- ClustSBM(g,4,n0=.7,iterations=6, burnin=0,estimate_evidence=FALSE)
stopifnot(identical(fit$clusterList,raw$clusterList),
          is.null(raw$log_marginal_likelihood),is.null(fit$logpost))

# Check sign and callback directly against split-sample THAMES on Karate.
club <- igraph::make_graph("Zachary")
fit <- ClustSBM(club,2,n0=.7,a0=.4,iterations=500,burnin=100,seed=2025,
                     relabel=FALSE)
z <- do.call(rbind,fit$clusterList)
stopifnot(all(rowSums(z)>0 & rowSums(z)<ncol(z)))
A <- igraph::as_adjacency_matrix(club,sparse=FALSE)
score <- function(z) BayesSBM:::log_posterior_cpp(A,2L,as.matrix(z),rep(.7,2),.4,FALSE)
inverse <- thamesblock::thamesblock(2,score,z,split=TRUE,seed=2025)$log_zhat_inv
stopifnot(isTRUE(all.equal(fit$log_marginal_likelihood,-as.numeric(inverse))))

# An odd node count avoids ECR matching ties. Exercise both odd and even
# sample splits and compare the accelerated calculation directly to THAMES.
set.seed(67)
A <- matrix(rbinom(25,1,.4),5,5)
diag(A) <- 0
states <- as.matrix(expand.grid(rep(list(0:1),5)))
states <- states[rowSums(states) %in% 1:4,,drop=FALSE]
score <- function(z) BayesSBM:::log_posterior_cpp(A,2L,z,c(1,1),.7,TRUE)
for (size in c(45L,120L)) {
  draws <- states[sample.int(nrow(states),size,replace=TRUE),,drop=FALSE]
  fast <- BayesSBM:::.binary_thames(draws,score(draws),score,5)
  ref <- thamesblock::thamesblock(2,score,draws,split=TRUE,seed=5)$log_zhat_inv
  stopifnot(length(fast)==1L, abs(fast-ref)<1e-12)
}

# Only two held-out score levels survive the ascending cutoff grid. When all
# held-out scores coincide, several cutoffs tie on error but can differ in size.
anchors <- matrix(rep(c(0L,0L,1L,1L),each=20L),nrow=20L)
training <- rep(0:3,length.out=10L)
binary_score <- function(z) (z[,5]==z[,1]) + 2*(z[,6]==z[,1])
for (held in list(rep(0:1,5L), rep(1L,10L))) {
  key <- c(training,held)
  sampled <- cbind(anchors,1L-key%%2L,1L-key%/%2L)
  fast <- BayesSBM:::.binary_thames(sampled,binary_score(sampled),binary_score,51L)
  ref <- thamesblock::thamesblock(2L,binary_score,sampled,split=TRUE,seed=51L)
  stopifnot(isTRUE(all.equal(fast,as.numeric(ref$log_zhat_inv),tolerance=1e-12)))
}

for (vary in c(FALSE,TRUE)) {
  # With 16 draws the truncation set uses the entire training half. Only
  # the middle node can change, and every draw has both clusters occupied.
  draws <- matrix(c(0L,0L,0L,1L,1L),16L,5L,byrow=TRUE)
  if (vary) draws[seq(2,16,2),3] <- 1L
  scored <- NULL
  record <- function(z) {
    scored <<- z
    score(z)
  }
  rng <- .Random.seed
  fast <- BayesSBM:::.binary_thames(draws,score(draws),record,5)
  stopifnot(identical(.Random.seed,rng),nrow(scored)==1L+vary)
  ref <- thamesblock::thamesblock(2,score,draws,split=TRUE,seed=5)$log_zhat_inv
  stopifnot(isTRUE(all.equal(fast,as.numeric(ref),tolerance=1e-12)))
}

# On an ECR tie, draws with equal row totals have the same overlap table.
# Include several totals and compare the integrated estimate and RNG state.
set.seed(173)
A_ties <- matrix(rbinom(36,1,.4),6,6)
diag(A_ties) <- 0L
all_states <- as.matrix(expand.grid(rep(list(0:1),6L)))
all_states <- all_states[rowSums(all_states) %in% 1:5,,drop=FALSE]
tied_score <- function(z) BayesSBM:::log_posterior_cpp(A_ties,2L,z,c(1,1),.7,TRUE)
scores <- tied_score(all_states)
pivot <- all_states[which.max(scores),]
ties <- rowSums(sweep(all_states,2L,pivot,"=="))==3L
stopifnot(length(unique(rowSums(all_states[ties,,drop=FALSE])))>1L)
rng <- .Random.seed
fast <- BayesSBM:::.binary_thames(all_states,scores,tied_score,5L)
ref <- thamesblock::thamesblock(2L,tied_score,all_states,split=TRUE,seed=5L)$log_zhat_inv
stopifnot(length(fast)==1L,abs(fast-ref)<1e-12,identical(rng,.Random.seed))

# A changed allocation must be rescored, even if its dimensions match both
# cached matrices. Independently allocated copies can share the saved scores.
calls <- 0L
score_rows <- function(x) { calls <<- calls+1L; rowSums(x) }
cached <- BayesSBM:::.cache_scores(score_rows)
x <- matrix(0L,5,4)
y <- x
y[3L,2L] <- 1L
for (m in list(x,y,x+0L,y+0L)) stopifnot(identical(cached(m),rowSums(m)))
stopifnot(calls==2L)
y[2L,2L] <- 1L
stopifnot(identical(cached(y),rowSums(y)),calls==3L)

# With every draw shared the full binary estimator and singleton calculation
# must retain the identical finite-sample uniform-volume correction.
for (S in c(4L,5L,128L)) {
  draw <- matrix(c(0L,0L,1L,1L,0L,1L),1L)
  net <- list(A=A_ties,directed=TRUE)
  scores <- rep(tied_score(draw),S)
  samples <- rep(list(draw),S)
  fit <- list(clusterList=samples,lps=scores,empty=c(0L,0L))
  rng <- .Random.seed
  fast <- BayesSBM:::.model_evidence(fit,net,c(1,1),.7,5L)$logZ
  full <- BayesSBM:::.binary_thames(do.call(rbind,samples),scores,tied_score,5L)
  stopifnot(identical(fast,-full),identical(.Random.seed,rng))
}

# Extremely small beta shapes can overflow log weights during augmentation.
# A nonfinite normalization must never silently assign the first cluster.
bad_weights <- tryCatch(
  ClustSBM(igraph::make_ring(5), G=2, a0=1e-315, seed=2025, iterations=100,
           burnin=0, estimate_evidence=FALSE, relabel=FALSE, sampler="uncollapsed"),
  error=conditionMessage)
stopifnot(is.character(bad_weights), grepl("allocation weights",bad_weights))

# Score a batch containing identical rows, adjacent moved vertices,
# an isolated vertex, and a diffuse relabelling that triggers a full recount.
# Every one-row call independently reconstructs all block counts.
for (directed in c(FALSE,TRUE)) {
  set.seed(732)
  n <- 65L
  A <- matrix(rbinom(n*n,1,.42),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0
  A[1,2] <- A[2,1] <- 1
  A[n,] <- A[,n] <- 0
  start <- rep_len(0:2,n)
  adjacent <- replace(start,1:2,c(2L,0L))
  isolated <- replace(adjacent,n,2L)
  z <- rbind(start,start,adjacent,isolated,rev(isolated),start,adjacent)
  for (input in list(A,methods::as(Matrix::Matrix(A,sparse=TRUE),"generalMatrix"))) {
    score <- function(x) BayesSBM:::log_posterior_cpp(input,3L,x,c(.5,1.3,2),.37,directed)
    ref <- vapply(seq_len(nrow(z)),function(i) score(z[i,,drop=FALSE]),numeric(1))
    stopifnot(identical(score(z),ref),
              inherits(try(score(rbind(z,rep(NA_real_,n))),silent=TRUE),"try-error"))
  }
}

# The Nobile occupancy table preserves each marginal even when patterns of
# jointly empty labels differ. Test common divisors, partial last columns,
# a single draw and both sides of the G=n boundary.
set.seed(173)
for (G in c(2L,7L,19L)) for (n in c(3L,25L)) for (S in c(1L,11L,30L)) {
  actual <- matrix(sample.int(G,n*S,replace=TRUE)-1L,S,n)
  actual[1L,] <- 0L
  for (times in c(1L,4L)) {
    z <- actual[rep(seq_len(S),each=times),,drop=FALSE]
    counts <- vapply(0:(G-1L),function(h) sum(rowSums(z==h)==0),integer(1))
    tab <- BayesSBM:::nobile_presence_cpp(counts,nrow(z))
    presence <- function(x) vapply(0:(G-1L),function(h) mean(rowSums(x==h)>0),numeric(1))
    stopifnot(identical(presence(tab),presence(z)),ncol(tab)<=min(G,n),
              nrow(tab)<=S)
    alpha <- rep_len(c(.7,1,1.3),G)
    delta <- function(x) thamesblock::compute_nobile_identity(0,x,alpha,n)
    stopifnot(identical(delta(tab),delta(z)))
  }
}

# Distinct labelled states can recur in any order. When there are too
# many varying columns for the index, changes can also cross batch edges.
set.seed(583)
for (directed in c(FALSE,TRUE)) {
  n <- 81L
  G <- 4L
  A <- matrix(as.integer(runif(n*n)<.1),n)
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  diag(A) <- 0L
  score <- function(z) BayesSBM:::log_posterior_cpp(A,G,z,c(1,.7,1.3,1),.17,directed)
  bank <- matrix(rep_len(0:3,n),8L,n,byrow=TRUE)
  bank[,c(1L,4L,80L)] <- sample.int(G,24L,TRUE)-1L
  ref <- vapply(1:8,function(i) score(bank[i,,drop=FALSE]),numeric(1))
  ids <- sample.int(8L,516L,TRUE)
  z <- bank[ids,,drop=FALSE]
  stopifnot(identical(score(z),ref[ids]))
  flipped <- c(128L,129L,130L,257L,385L)
  z[flipped,] <- (z[flipped,]+1L)%%G
  expected <- ref[ids]
  expected[flipped] <- vapply(flipped,function(i) score(z[i,,drop=FALSE]),numeric(1))
  for (type in c("integer","double")) {
    storage.mode(z) <- type
    stopifnot(identical(score(z),expected))
  }
  z[515L,n] <- .5
  stopifnot(inherits(try(score(z),silent=TRUE),"try-error"))
}

# Every relative inverse mass and every orbit indicator is one for a
# constant fully occupied Chib sample, including when all nodes are singletons.
for (z in list(matrix(0:2,1L),matrix(rep(0:2,c(4,2,1)),1L))) {
  G <- 3L
  graph <- igraph::make_ring(length(z))
  net <- BayesSBM:::.network(graph)
  alpha <- c(1,.8,1.2)
  scores <- rep(BayesSBM:::log_posterior_cpp(net$A,G,z,alpha,1,FALSE),31L)
  fit <- list(lps=scores,clusterList=rep(list(z),length(scores)),empty=integer(G))
  ref <- function(fit) -as.numeric(thamesblock::ChibPartition(fit$lps,
                             lapply(fit$clusterList,function(x) c(x,x[1L])),G))
  stopifnot(identical(BayesSBM:::.model_evidence(fit,net,alpha,1,7L)$logZ,ref(fit)))
  fit$lps[3L] <- fit$lps[3L]-.25
  stopifnot(identical(BayesSBM:::.model_evidence(fit,net,alpha,1,7L)$logZ,ref(fit)))
}

# On an almost complete graph, update successive scores across moves of
# vertices with zero gaps, reciprocal gaps, and gaps to another moving vertex.
for (directed in c(FALSE,TRUE)) {
  n <- 192L
  A <- matrix(1L,n,n)
  A[1,2] <- A[2,1] <- A[3,1] <- 0L
  if (!directed) A[1,3] <- 0L
  diag(A) <- 0L
  labels <- rep_len(0:3,n)
  draws <- rbind(labels,replace(labels,1:4,2L),rep(0L,n),labels,
                 replace(labels,5L,2L),replace(labels,1:3,3L))
  p <- BayesSBM:::prepare_network_cpp(A,directed)
  score <- function(graph,x) BayesSBM:::log_posterior_cpp(graph,4L,x,c(.5,1,1,3),.73,directed)
  reference <- vapply(seq_len(nrow(draws)),function(i) score(A,draws[i,,drop=FALSE]),numeric(1))
  stopifnot(identical(score(p,draws),reference))
  BayesSBM:::release_network_cpp(p)
}

# THAMES receives the same matrix as rbind, including for legacy or named
# draws. Seventeen rows exercise a partial final block in the native copy.
rows <- lapply(1:17,function(j) matrix((1:5+j)%%3L,1L))
for (samples in list(rows,rep(rows[c(2L,1L)],each=17L),setNames(rows,letters[1:17]),
                     list(matrix(integer(),1L,0L)),list(as.double(rows[[1L]])),
                     list(structure(rows[[1L]],dimnames=list("draw",letters[1:5]))))) {
  stopifnot(identical(BayesSBM:::.allocation_matrix(samples),do.call(rbind,samples)))
}

# Directed sim01, lambda=.5, replicate 7. A few successive empty allocations
# give a noisy p0. Compare with the general THAMES routine on the same chain.
A <- matrix(0L,10L,10L)
A[c(1,3,4,10),5] <- A[c(1,3,8,10),6] <- A[c(1,3,4,8),9] <- 1L
fit <- ClustSBM(A,2L,iterations=1000L,burnin=2000L,seed=67L,relabel=FALSE)
cmp <- fit$evidence_comparison
draws <- BayesSBM:::.allocation_matrix(fit$clusterList)
score <- function(z) BayesSBM:::log_posterior_cpp(A,2L,z,c(1,1),1,TRUE)
ref <- thamesblock::thamesblock(2L,score,draws,split=TRUE,seed=67L)
stopifnot(cmp$method=="THAMES",cmp$p0_log_variance>cmp$thames_log_variance,
          abs(ref$log_zhat_inv+fit$log_marginal_likelihood)<1e-10)

# Exact uniform held-out sample over all labelled states. Regardless of empty
# labels, prior exchangeability classes, or the subset covered by the box,
# its symmetrized reciprocal weights integrate to the known reciprocal mass.
G <- 4L
states <- as.matrix(expand.grid(rep(list(0:3),3L)))
rows <- lapply(seq_len(nrow(states)),function(i) states[i,,drop=FALSE])
train <- rep(list(matrix(c(0L,0L,2L),1L),matrix(c(0L,1L,2L),1L)),32L)
samples <- c(train,rows)
for (alpha in list(rep(1,4L),c(1,1,2,2),1:4)) {
  score <- function(z) rep(0,nrow(z))
  th <- BayesSBM:::.empty_thames(samples,rep(0,length(samples)),alpha,score,7L)
  correction <- log((length(samples)+1)/(length(samples)+2))
  stopifnot(is.finite(th$variance),abs(th$logZ-log(nrow(states))-correction)<1e-12)
}
