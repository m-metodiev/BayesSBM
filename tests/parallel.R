library(BayesSBM)

graph <- igraph::make_ring(5, directed = TRUE)
counts <- c(3L, 2L, 3L)
args <- list(Y = graph, G = counts, seed = 38, init = "RANDOM",
             n_dirichlet = list(c(.5, 1, 2), c(2, 1), c(1, 1, 1)),
             iterations = 75, burnin = 10)
fields <- c("clusterList", "lps", "membership", "membership_draws",
            "membership_matrix", "log_marginal_likelihood", "evidence_comparison", "parameters", "sampler",
            "chain_modes", "selected_chain")
for (sampler in c("collapsed", "uncollapsed")) for (evidence in c(TRUE, FALSE)) {
  args$sampler <- sampler
  args$chains <- if (sampler=="uncollapsed") 3L else 1L
  args$estimate_evidence <- args$relabel <- evidence
  serial <- do.call(ClustSBM, args)
  rng <- .Random.seed
  output <- capture.output(
    result <- do.call(ClustSBM, c(args, list(cores = 2, progress = evidence))), type="message")
  if (evidence) {
    milestone <- sprintf("%d/%d chains sampled",2L*args$chains,3L*args$chains)
    stopifnot(any(grepl(milestone,output)), any(grepl("100%  Done",output)))
  } else stopifnot(!length(output))
  stopifnot(identical(.Random.seed, rng), identical(names(result), as.character(counts)),
            identical(lapply(result, "[", fields), lapply(serial, "[", fields)))
}
stopifnot(inherits(try(ClustSBM(graph, G = 2, cores = 0), silent = TRUE), "try-error"))

# Two workers split an odd number of chains for the same G. A tied mode
# chooses the first chain and R ends at the serial last chain's RNG state.
for (k in c(1L,3L)) for (sampler in c("collapsed","uncollapsed")) {
  args <- list(Y=graph,G=k,iterations=40L,burnin=8L,chains=5L,seed=133L,
               sampler=sampler,estimate_evidence=TRUE,init="HCLUST")
  serial <- do.call(ClustSBM,args)
  rng <- .Random.seed
  for (bar in c(FALSE,TRUE)) {
    output <- capture.output(
      result <- do.call(ClustSBM,c(args,list(cores=2L,progress=bar))),type="message")
    stopifnot(identical(result[fields],serial[fields]),identical(.Random.seed,rng))
    if (k==1L) stopifnot(identical(result$selected_chain,1L))
    if (bar) stopifnot(any(grepl("2/5 chains sampled",output)),any(grepl("5/5 chains sampled",output)))
  }
}

# Socket workers must register sparse Matrix dimension and transpose methods
# before attempting the first automatic start.
sparse <- igraph::as_adjacency_matrix(graph,sparse=TRUE)
args <- list(Y=sparse,G=c(2L,3L),iterations=40L,burnin=8L,seed=51L,progress=FALSE,
             estimate_evidence=FALSE)
serial <- do.call(ClustSBM,args)
rng <- .Random.seed
parallel_fit <- do.call(ClustSBM,c(args,list(cores=2L)))
stopifnot(identical(lapply(serial,"[",fields),lapply(parallel_fit,"[",fields)),
          identical(rng,.Random.seed))

# Two independent fully occupied models can run the package estimator on
# workers. Include the final RNG state, printed probabilities and draw order.
set.seed(193)
n <- 48L
z <- rep_len(0:3,n)
A <- matrix(as.integer(runif(n*n)<ifelse(outer(z,z,"=="),.82,.018)),n)
diag(A) <- 0L
args <- list(Y=A,G=3:4,init="HCLUST",iterations=80L,burnin=60L,seed=217L,progress=FALSE)
text <- capture.output(serial <- do.call(ClustSBM,args))
endpoint <- .Random.seed
parallel_text <- capture.output(parfit <- do.call(ClustSBM,c(args,list(cores=2L))))
stopifnot(identical(parallel_text,text),identical(.Random.seed,endpoint),
          identical(lapply(serial,"[",fields),lapply(parfit,"[",fields)))
for (i in seq_along(parfit)) {
  fit <- parfit[[i]]
  stopifnot(!"worker_log_evidence" %in% names(fit),
            length(fit$membership_draws)==args$iterations,
            all(vapply(fit$clusterList,function(x)length(unique(as.integer(x)))==args$G[i],logical(1))),
            is.finite(fit$log_marginal_likelihood))
}

# Socket transfers can reference an earlier allocation row, including after
# an intervening draw. Replay unequal and repeated rows in their original order.
rows <- lapply(1:360,function(i) matrix(rep.int(i,70L),nrow=1L))
fit <- list(clusterList=c(rows,rev(rows),rep(rows[1:2],80L)),lps=seq_len(880L))
state <- .Random.seed
packed <- BayesSBM:::.pack_worker_fit(fit)
restored <- BayesSBM:::.unpack_worker_fit(unserialize(serialize(packed,NULL)))
stopifnot(length(packed$clusterList)<length(fit$clusterList),
          identical(restored,fit),identical(state,.Random.seed),
          identical(BayesSBM:::.pack_worker_fit(list(clusterList=rows)),list(clusterList=rows)))
restored$clusterList[[1L]][1L] <- -1L
stopifnot(identical(restored$clusterList[[720L]],fit$clusterList[[1L]]))

# Exercise both assignment strategies above the worker transfer threshold.
# For G=1 every retained allocation is the same matrix on the sending worker.
A <- igraph::make_ring(128L,directed=TRUE)
for (split in c(FALSE,TRUE)) {
  args <- list(Y=A,G=if (split) 1L else c(1L,2L),chains=if (split) 3L else 1L,
               init="RANDOM",sampler=if (split) "uncollapsed" else "collapsed",
               iterations=180L,burnin=30L,seed=217L,progress=FALSE)
  txt <- capture.output(serial <- do.call(ClustSBM,args))
  endpoint <- .Random.seed
  txt2 <- capture.output(workers <- do.call(ClustSBM,c(args,list(cores=2L))))
  keep <- function(f) f[setdiff(names(f),c("graph","metagraph"))]
  stopifnot(identical(txt,txt2),identical(endpoint,.Random.seed),
            if (split) identical(keep(workers),keep(serial)) else
              identical(lapply(workers,keep),lapply(serial,keep)))
}

# Every field width, including a partial last byte, must restore the original
# 1-by-n integer matrices. Retained sweeps may reference a nonadjacent row.
for (k in c(2L,3L,5L,17L,256L,257L)) for (n in c(256L,257L,263L)) {
  unique_rows <- lapply(0:259,function(i) matrix((seq_len(n)+i)%%k,1L))
  fit <- list(clusterList=c(unique_rows,rev(unique_rows)),empty=integer(k))
  state <- .Random.seed
  packed <- BayesSBM:::.pack_worker_fit(fit)
  if (k<=256L) {
    bits <- if (k<=2L) 1L else if (k<=4L) 2L else if (k<=16L) 4L else 8L
    stopifnot(is.raw(packed$clusterList),attr(packed$clusterList,"bits")==bits,
              nrow(packed$clusterList)==ceiling(n*bits/8))
  } else stopifnot(is.list(packed$clusterList))
  restored <- BayesSBM:::.unpack_worker_fit(unserialize(serialize(packed,NULL)))
  stopifnot(identical(fit,restored),identical(state,.Random.seed))
}

# A value that would lose a bit or a row with additional attributes must be
# sent as an ordinary R object. The receiver rejects inconsistent dimensions.
probe <- rep(list(matrix(0L,1L,1024L)),64L)
probe[[31L]][8L] <- 4L
stopifnot(is.null(BayesSBM:::pack_worker_labels_cpp(probe,4L)))
probe[[31L]][8L] <- 0L
wire <- BayesSBM:::pack_worker_labels_cpp(probe,4L)
attr(wire,"nodes") <- 24L
attr(probe[[5L]],"note") <- "retain"
stopifnot(inherits(try(BayesSBM:::unpack_worker_labels_cpp(wire),silent=TRUE),"try-error"),
          is.null(BayesSBM:::pack_worker_labels_cpp(probe,4L)))
