library(BayesSBM)

# Independent dense reference on small fixtures. Compare objectives to allow
# different floating-point accumulation orders on mathematically tied draws.
losses <- function(rows) {
  similarities <- lapply(rows,function(z) outer(as.integer(z),as.integer(z),"=="))
  p <- Reduce("+",similarities)/length(rows)
  cbind(vi=vapply(similarities,function(s) {
    mean(log2(rowSums(s))+log2(rowSums(p))-2*log2(rowSums(p*s)))
  },numeric(1)), binder=vapply(similarities,function(s) {
    sum((s*(1-p)+(!s)*p)[lower.tri(p)])
  },numeric(1)))
}

set.seed(431)
constant <- list(matrix(4L,1L,3L),matrix(0L,1L,3L))
for (vi in c(FALSE,TRUE)) {
  stopifnot(BayesSBM:::consensus_draw_cpp(constant,2L,5L,vi)==2L,
            BayesSBM:::consensus_draw_cpp(constant,1:2,5L,vi)==1L)
}
for (n in c(5L,40L)) {
  pool <- replicate(if (n==5L) 80L else 6L, sample.int(3,n,replace=TRUE)-1L,simplify=FALSE)
  pool <- Filter(function(z) length(unique(z))==3L,pool)
  # Permanently co-clustered nodes, permuted label names, unequal frequencies,
  # and interleaved empty-cluster draws excluded from both scoring and search.
  rows <- lapply(sample(pool,100L,replace=TRUE),function(z)
    matrix(sample(c(0L,2L,4L))[rep(z+1L,c(3L,rep(1L,n-1L)))],nrow=1L))
  rows[seq(2,100,by=9)] <- list(matrix(4L,1L,n+2L))
  use <- BayesSBM:::.max_occupancy_draws(rows)
  scores <- losses(rows[use])
  for (m in c("vi","binder")) {
    j <- BayesSBM:::consensus_draw_cpp(rows,use,5L,m=="vi")
    mins <- which(abs(scores[,m]-min(scores[,m]))<1e-10)
    stopifnot(j==use[mins[1L]])
  }
}

g <- igraph::make_graph("Zachary")
fit <- function(...) ClustSBM(g,G=6,seed=2025,progress=FALSE,...)
default <- fit()
map <- fit(membership_method="map")
raw <- fit(relabel=FALSE)
stopifnot(identical(default$membership_method,"map"),identical(default$membership,map$membership),
          identical(map$membership,as.integer(BayesSBM:::.restricted_map(raw))))
use <- map$membership_draws
scores <- losses(raw$clusterList[use])
for (m in c("vi","binder")) {
  result <- fit(membership_method=m)
  j <- use[which(abs(scores[,m]-min(scores[,m]))<1e-10)[1L]]
  expected <- as.integer(raw$clusterList[[j]])
  stopifnot(identical(result$membership_method,m),identical(result$membership,expected),
            identical(result$membership_draws,use),identical(result$lps,map$lps),
            identical(result$log_marginal_likelihood,map$log_marginal_likelihood),
            identical(BayesSBM:::.display_membership(result),expected),
            all(igraph::V(result$metagraph)$group_size==tabulate(expected+1L,6L)))
  aligned <- do.call(rbind,result$clusterList[use])
  freq <- vapply(0:5,function(h) colMeans(aligned==h),numeric(ncol(aligned)))
  stopifnot(isTRUE(all.equal(unname(result$membership_matrix),freq)))
}
stopifnot(inherits(try(fit(membership_method="unknown"),silent=TRUE),"try-error"))
