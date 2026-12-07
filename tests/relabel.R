library(BayesSBM)

# A three-cycle distinguishes a permutation from its inverse. A fourth
# group is empty in the pivot. Tied matches prefer the identity.
p <- matrix(c(0L,0L,1L,1L,2L,2L),nrow=1L)
cycled <- matrix(c(1L,1L,2L,2L,0L,0L),nrow=1L)
stopifnot(identical(BayesSBM:::.align_ecr(list(cycled),p,rep(1,4))[[1L]],p))
partial <- BayesSBM:::.align_ecr(list(cycled),p,c(1,1,2,1))[[1L]]
stopifnot(identical(partial==2L,cycled==2L))

# The overall best draw uses one cluster. Two distinct draws tie within the
# maximum observed occupancy of two, even though label 2 is available.
example <- list(clusterList=list(matrix(c(0L,0L,0L),1),matrix(c(0L,2L,0L),1),
                                 matrix(c(2L,2L,0L),1)), lps=c(-1,-3,-3))
stopifnot(identical(BayesSBM:::.restricted_map(example),example$clusterList[[2]]))

for (directed in c(TRUE,FALSE)) {
  g <- igraph::make_ring(6,directed=directed)
  g <- igraph::set_vertex_attr(g,"name",value=letters[1:6])
  raw <- ClustSBM(g,3,seed=735,iterations=61, burnin=0,relabel=FALSE)
  fit <- ClustSBM(g,3,seed=735,iterations=51,burnin=10)
  occupied <- vapply(raw$clusterList,function(z) sum(tabulate(z+1L,3)>0L),integer(1))
  best <- order(-occupied,-raw$lps)[1L]
  stopifnot(identical(fit$graph,g),identical(raw$graph,g),
            identical(raw$membership,as.integer(raw$clusterList[[best]])),
            is.null(raw$membership_matrix),identical(dim(fit$membership_matrix),c(6L,3L)))
  keep <- 11:61
  best_kept <- order(-occupied[keep],-raw$lps[keep])[1L]
  ref <- raw$clusterList[[keep[best_kept]]]
  stopifnot(identical(fit$membership,as.integer(ref)),
            identical(fit$clusterList[[best_kept]],ref))
  for (i in seq_along(keep)) {
    z <- raw$clusterList[[keep[i]]]
    aligned <- fit$clusterList[[i]]
    stopifnot(identical(outer(c(z),c(z),"=="),outer(c(aligned),c(aligned),"==")))
    scores <- apply(rbind(c(0,1,2),c(0,2,1),c(1,0,2),c(1,2,0),c(2,0,1),c(2,1,0)),
                    1,function(perm) sum(perm[z+1L]==c(ref)))
    stopifnot(sum(aligned==ref)==max(scores))
  }
  eligible <- which(occupied[keep]==max(occupied[keep]))
  stopifnot(identical(fit$membership_draws,eligible),length(eligible)<length(keep))
  draws <- do.call(rbind,fit$clusterList[eligible])
  stopifnot(is.finite(fit$log_marginal_likelihood), is.null(fit$logpost))
  stopifnot(identical(raw$lps[keep],fit$lps),
            identical(rownames(fit$membership_matrix),letters[1:6]),
            max(abs(rowSums(fit$membership_matrix)-1))<1e-12,
            all(fit$membership_matrix==sapply(0:2,function(k) colMeans(draws==k))))
}

one <- ClustSBM(igraph::make_empty_graph(1),1,iterations=1, burnin=0,relabel=TRUE)
stopifnot(identical(one$membership,0L),identical(dim(one$membership_matrix),c(1L,1L)),
          one$membership_matrix[1,1]==1)
grDevices::pdf(tempfile(fileext=".pdf"))
stopifnot(identical(plot(one),one),identical(plot(fit),fit),identical(plot(raw),raw))
A <- matrix(c(0,1,1,0),2L,dimnames=list(c("a","b"),c("a","b")))
from_matrix <- ClustSBM(A,1,iterations=1, burnin=0)
stopifnot(!igraph::is_directed(from_matrix$graph),
          identical(igraph::as_adjacency_matrix(from_matrix$graph,sparse=FALSE),A),
          identical(plot(from_matrix),from_matrix))
legacy <- fit
legacy$graph <- NULL
legacy$membership <- legacy$membership_matrix
stopifnot(identical(plot(legacy,graph=g),legacy))
grDevices::dev.off()

# Inspect rendered text for a named graph, then give only one vertex a label.
plot_text <- function(g) {
  path <- tempfile(fileext=".ps")
  grDevices::postscript(path,useKerning=FALSE)
  plot(from_matrix,graph=g)
  grDevices::dev.off()
  readLines(path,warn=FALSE)
}
blank <- plot_text(from_matrix$graph)
labelled <- plot_text(igraph::set_vertex_attr(from_matrix$graph,"label",value=c("ALPHA",NA)))
stopifnot(!any(grepl("\\((a|b|1|2|a/0|b/0)\\)",blank)),
          any(grepl("(ALPHA)",labelled,fixed=TRUE)),
          !any(grepl("\\((b|NA)\\)",labelled)))

grDevices::pdf(tempfile(fileext=".pdf"))
stopifnot(identical(plot(raw,type="metagraph"),raw),identical(plot(fit,type="metagraph"),fit))
grDevices::dev.off()

# WCAG relative luminance of the default fills; black labels need 4.5:1.
for (k in c(1L,3L,10L,25L)) {
  colors <- BayesSBM:::.map_colors(k)
  rgb <- grDevices::col2rgb(colors)/255
  linear <- ifelse(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)^2.4)
  luminance <- c(.2126,.7152,.0722) %*% linear
  stopifnot(length(colors)==k,all((luminance+.05)/.05>=4.5))
}

# Check proposed allocations (including an empty group) against analytic masses.
for (directed in c(TRUE,FALSE)) {
  edge <- igraph::graph_from_edgelist(matrix(1:2,nrow=1),directed=directed)
  A <- igraph::as_adjacency_matrix(edge,sparse=FALSE)
  score <- function(z) BayesSBM:::log_posterior_cpp(A,2L,z,c(1,3),2,directed)
  z <- rbind(c(0,0),c(0,1),c(1,0),c(1,1))
  prior <- c(2,3,3,12)/20
  likelihood <- if (directed) c(1/5,1/4,1/4,1/5) else rep(1/2,4)
  stopifnot(isTRUE(all.equal(score(z),log(prior*likelihood))),
            inherits(try(score(matrix(c(0,.5),nrow=1L)),silent=TRUE),"try-error"))
}

# Check the compiled matching objective, including its preference for fixed
# labels, against all 24 permutations on draws with four occupied clusters.
labels <- 0:3
permutations <- as.matrix(expand.grid(rep(list(labels),4)))
permutations <- permutations[apply(permutations,1,function(x) !anyDuplicated(x)),]
set.seed(738)
pivot <- matrix(sample(rep(labels,3)),1)
draws <- replicate(24,matrix(sample(rep(labels,3)),1),simplify=FALSE)
aligned <- BayesSBM:::.align_ecr(draws,pivot,rep(1,4))
for (i in seq_along(draws)) {
  z <- as.integer(draws[[i]])
  mapping <- as.integer(aligned[[i]])[match(labels,z)]
  score <- function(p) 5*sum(p[z+1L]==pivot)+sum(p==labels)
  stopifnot(identical(sort(mapping),labels),
            score(mapping)==max(apply(permutations,1,score)))
}

# An identity alignment returns a plain one-row matrix for every input shape.
# A caller can edit a shared result without altering the input or another draw.
plain <- matrix(rep_len(0:2,90L),1L)
decorated <- structure(plain,note="raw",dimnames=list("draw",as.character(seq_len(ncol(plain)))))
rows <- list(plain,decorated,as.integer(plain),matrix(as.integer(plain),ncol=1L))
aligned <- BayesSBM:::align_ecr_cpp(rows,as.integer(plain),3L,list(0:2),TRUE)
stopifnot(all(vapply(aligned,identical,logical(1),plain)),
          identical(attr(aligned,"permutation"),matrix(rep(0:2,4L),3L)))
aligned[[1L]][1L,1L] <- 9L
stopifnot(rows[[1L]][1L,1L]==0L,aligned[[2L]][1L,1L]==0L)

# An allocation may recur after a different permutation and then repeat
# immediately. The uncollapsed fit needs the permutation for every visit.
visits <- c(1L,2L,1L,1L,2L,3L,1L,2L)
third <- matrix(c(0L,0L,1L,0L,2L,2L),1L)
bank <- list(cycled,p,third)
revisited <- BayesSBM:::align_ecr_cpp(bank[visits],p,4L,list(0:3),TRUE)
expected_perm <- cbind(c(2L,0L,1L,3L),0:3,0:3)
stopifnot(identical(attr(revisited,"permutation"),expected_perm[,visits]),
          all(vapply(seq_along(visits),function(i)
            identical(revisited[[i]],if(visits[i]==3L) third else p),logical(1))))
eligible <- c(6L,2L,6L,1L,8L,3L,6L)
reference <- do.call(rbind,revisited[eligible])
stopifnot(identical(BayesSBM:::membership_frequencies_cpp(revisited,eligible,4L),
                    vapply(0:3,function(g) colMeans(reference==g),numeric(ncol(reference)))))

# A majority in every occupied pivot column fixes the ECR result. A change
# confined to a tiny pivot cluster can require matching even when almost all
# labels agree. Check against exhaustive matching for that case as well.
p <- rep(0:2,c(86,8,2))
near <- near_tie <- p
near[24L] <- 1L
near_tie[89:96] <- c(rep(2L,6),1L,1L)
draws <- lapply(list(near,near_tie,p),matrix,nrow=1)
res <- BayesSBM:::align_ecr_cpp(draws,p,3L,list(0:2),TRUE)
perm <- rbind(c(0,1,2),c(0,2,1),c(1,0,2),c(1,2,0),c(2,0,1),c(2,1,0))
for (i in seq_along(draws)) {
  score <- apply(perm,1,function(m) 4*sum(m[draws[[i]]+1L]==p)+sum(m==0:2))
  stopifnot(identical(as.integer(attr(res,"permutation")[,i]),as.integer(perm[which.max(score),])),
            all(res[[i]]==perm[which.max(score),][draws[[i]]+1L]))
}
invalid <- near
invalid[50L] <- NA_integer_
stopifnot(inherits(try(BayesSBM:::align_ecr_cpp(list(invalid),p,3L,list(0:2)),silent=TRUE),"try-error"))

# Two different swaps tie at the maximum ECR objective. The established
# traversal order chooses the swap of labels 1 and 2.
tied <- matrix(c(0L,1L,1L,0L,2L,1L,1L,1L,2L),1L)
solution <- BayesSBM:::align_ecr_cpp(list(tied),rep(0:2,each=3L),3L,list(0:2),TRUE)
stopifnot(identical(attr(solution,"permutation")[,1L],c(0L,2L,1L)))

# Identity runs, sparse swaps and dense permutations must move both block
# axes in the same direction. Keep attributes and the original draws intact.
G <- 16L
id <- seq_len(G)
swap <- replace(id,c(2L,14L),c(14L,2L))
cycle <- c(id[-1L],id[1L])
maps <- cbind(id,id,swap,id,cycle,rev(id),swap,id,id)
S <- ncol(maps)
parameters <- list(proportions=matrix(seq_len(S*G)/17,S,G),
                   edge_probabilities=array(seq_len(S*G*G)/31,c(G,G,S)),
                   note="uncollapsed")
attr(parameters,"source") <- "test"
dimnames(parameters$edge_probabilities) <- list(letters[id],letters[id],as.character(seq_len(S)))
attr(parameters$edge_probabilities,"units") <- "probability"
parameters$edge_probabilities[3L,5L,7L] <- NA_real_
reference <- parameters
for (s in seq_len(S)) {
  inverse <- order(maps[,s])
  reference$proportions[s,] <- parameters$proportions[s,inverse]
  reference$edge_probabilities[,,s] <- parameters$edge_probabilities[inverse,inverse,s]
}
before <- serialize(parameters,NULL)
after <- BayesSBM:::align_parameters_cpp(parameters,maps-1L)
stopifnot(identical(reference,after),identical(before,serialize(parameters,NULL)))
bad <- maps-1L
bad[1L,S] <- bad[2L,S]
stopifnot(inherits(try(BayesSBM:::align_parameters_cpp(parameters,bad),silent=TRUE),"try-error"))

# With two labels a strict majority of disagreements selects the swap. Include
# exact ties, a repeated reference, repeated eligible indices and an empty label.
pivot <- c(0L,0L,1L,1L)
draws <- lapply(0:15,function(mask) matrix(as.integer(intToBits(mask)[1:4]),1L))
draws <- c(draws,draws[c(1L,6L,1L)])
eligible <- c(seq_along(draws),1L,1L,3L)
expected <- lapply(draws,function(z) if (sum(z!=pivot)>2L) 1L-z else z)
aligned <- BayesSBM:::align_ecr_cpp(draws,pivot,2L,list(1:0),TRUE)
stopifnot(identical(attr(aligned,"permutation")[1,],as.integer(vapply(draws,
    function(z) sum(z!=pivot)>2L,logical(1)))))
attr(aligned,"permutation") <- NULL
stopifnot(identical(aligned,expected))
rows <- do.call(rbind,expected[eligible])
stopifnot(identical(BayesSBM:::membership_frequencies_cpp(aligned,eligible,2L),
                    cbind(colMeans(rows==0L),colMeans(rows==1L))))
for (bad in c(-1L,2L,NA_integer_)) {
  invalid <- list(matrix(c(0L,bad,1L,1L),1L))
  stopifnot(inherits(try(BayesSBM:::align_ecr_cpp(invalid,pivot,2L,list(0:1)),silent=TRUE),"try-error"),
            inherits(try(BayesSBM:::membership_frequencies_cpp(invalid,1L,2L),silent=TRUE),"try-error"))
}

# An imbalanced pivot can give many identical overlap cells. Compare with
# all permutations under both ECR criteria, and include a nonexchangeable label.
set.seed(217)
n <- 259L
pivot <- rep_len(c(rep.int(0L,20L),1:3),n)
single <- matrix(pivot,1L)
swapped <- matrix(c(1L,0L,2L,3L)[pivot+1L],1L)
partial <- single
partial[c(1L,37L,145L,258L)] <- c(2L,2L,1L,3L)
rows <- list(single,swapped,partial,matrix(sample.int(4L,n,TRUE)-1L,1L))
aligned <- BayesSBM:::align_ecr_cpp(rows,pivot,4L,list(0:2),TRUE)
maps <- rbind(c(0:2,3L),c(0L,2L,1L,3L),c(1L,0L,2L,3L),
              c(1L,2L,0L,3L),c(2L,0L,1L,3L),c(2L,1L,0L,3L))
for (i in seq_along(rows)) {
  score <- function(m) 5*sum(m[rows[[i]]+1L]==pivot)+sum(m==0:3)
  m <- attr(aligned,"permutation")[,i]
  stopifnot(score(m)==max(apply(maps,1,score)),identical(aligned[[i]],matrix(m[rows[[i]]+1L],1L)))
}

# Excluding the first draw, repeat indices in a different order with a short
# final block. Direct and deferred counts must sum to the same frequency.
eligible <- c(3L,4L,2L,2L,3L,2L,3L,4L,3L)
draws <- do.call(rbind,aligned[eligible])
expected <- vapply(0:3,function(g) colMeans(draws==g),numeric(n))
stopifnot(identical(BayesSBM:::membership_frequencies_cpp(aligned,eligible,4L),expected))
for (i in c(1L,144L,n)) {
  bad <- single
  bad[i] <- NA_integer_
  stopifnot(inherits(try(BayesSBM:::membership_frequencies_cpp(
    list(single,bad),c(1L,2L,1L,2L),4L),silent=TRUE),"try-error"),
    inherits(try(BayesSBM:::align_ecr_cpp(list(bad),pivot,4L,list(0:3)),silent=TRUE),"try-error"))
}

# Revisit more distinct draws than the small ECR cache can hold. The
# permutation and eligible counts must be independent of visit order.
set.seed(217L)
pivot <- rep_len(0:3,24L)
bank <- replicate(601L,matrix(sample(pivot),1L),simplify=FALSE)
blocks <- list(c(0L,2L),c(1L,3L))
once <- BayesSBM:::align_ecr_cpp(bank,pivot,4L,blocks,TRUE)
for (S in c(2048L,16384L)) {
  visit <- sample.int(length(bank),S,TRUE)
  aligned <- BayesSBM:::align_ecr_cpp(bank[visit],pivot,4L,blocks,TRUE)
  stopifnot(identical(attr(aligned,"permutation"),attr(once,"permutation")[,visit]))
  attr(aligned,"permutation") <- NULL
  stopifnot(identical(aligned,once[visit]))
  eligible <- sample.int(S,S,TRUE)
  membership <- BayesSBM:::membership_frequencies_cpp(aligned,eligible,4L)
  rows <- do.call(rbind,once[visit[eligible]])
  stopifnot(identical(membership,vapply(0:3,function(g) colMeans(rows==g),numeric(length(pivot)))))
}

# In a binary directed model, a swap exchanges both diagonal cells and both
# off-diagonal cells. Reordering the axes leaves all array attributes intact.
perm <- cbind(0:1,1:0,1:0,0:1,1:0)
S <- ncol(perm)
parameters <- list(proportions=matrix(seq_len(S*2)/20,S,2L),
                   edge_probabilities=array(seq_len(4*S)/25,c(2L,2L,S)))
attr(parameters$edge_probabilities,"source") <- "directed"
expected <- parameters
for (s in seq_len(S)) {
  pos <- perm[,s]+1L
  expected$proportions[s,] <- parameters$proportions[s,pos]
  expected$edge_probabilities[,,s] <- parameters$edge_probabilities[pos,pos,s]
}
stopifnot(identical(BayesSBM:::align_parameters_cpp(parameters,perm),expected))
for (bad in list(c(0L,0L),c(1L,1L),c(0L,2L),c(NA_integer_,0L))) {
  invalid <- perm
  invalid[,S] <- bad
  stopifnot(inherits(try(BayesSBM:::align_parameters_cpp(parameters,invalid),silent=TRUE),"try-error"))
}
