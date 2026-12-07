library(BayesSBM)

# Reconstruct the stored probabilities for old fits from sparse edges, including
# empty clusters, a singleton, and within-cluster ties.
A <- matrix(0,5,5)
A[rbind(c(1,2),c(1,3),c(3,2),c(2,3),c(4,5))] <- 1
assigned <- c(1L,1L,2L,3L,3L)
for (directed in c(TRUE,FALSE)) {
  X <- if (directed) A else pmax(A,t(A))
  mode <- if (directed) "directed" else "undirected"
  g <- igraph::graph_from_adjacency_matrix(X,mode=mode)
  meta <- BayesSBM:::.metagraph(list(A=X,directed=directed),4L,assigned-1L)
  direct <- BayesSBM:::.cluster_rates(g,assigned,4L,NULL)
  stored <- BayesSBM:::.cluster_rates(g,assigned,4L,meta)
  # Saved fits from earlier versions can contain NA on the singleton diagonal.
  legacy_rates <- stored
  legacy_rates[2,2] <- NA_real_
  legacy <- igraph::set_graph_attr(meta,"connection_probability",legacy_rates)
  stopifnot(identical(BayesSBM:::.cluster_rates(g,assigned,4L,legacy),stored),
            isTRUE(all.equal(direct,unname(stored))),direct[2,2]==1,
            all(is.na(direct[4,])), direct[1,2]==1,
            direct[2,1]==if (directed) 0.5 else 1)
  fit <- structure(list(graph=g,membership=assigned-1L,metagraph=meta),class="BayesSBM_fit")
  grDevices::pdf(NULL)
  for (type in c("overview","matrix","atlas"))
    stopifnot(identical(plot(fit,type=type,layout=igraph::layout_in_circle),fit))
  grDevices::dev.off()
}

# Exercise automatic dispatch on both sides of the threshold. Inspect the
# emitted titles so a silent fallback to the ordinary network plot fails.
render <- function(n,type=NULL) {
  g <- igraph::make_ring(n)
  g <- igraph::set_graph_attr(g,"layout",igraph::layout_in_circle(g))
  fit <- structure(list(graph=g,membership=rep(0:1,length.out=n),
                        log_marginal_likelihood=-100),class="BayesSBM_fit")
  fits <- structure(list("2"=fit),class=c("BayesSBM_fits","list"))
  file <- tempfile(fileext=".ps")
  grDevices::postscript(file,horizontal=FALSE,useKerning=FALSE)
  set.seed(193)
  rng <- .Random.seed
  args <- if (is.null(type)) list() else list(type=type)
  result <- do.call(plot,c(list(x=fits),args))
  grDevices::dev.off()
  stopifnot(identical(result,fit),identical(.Random.seed,rng))
  output <- readLines(file,warn=FALSE)
  unlink(file)
  c(atlas=any(grepl("Nodes in each cluster",output,fixed=TRUE)),
    matrix=any(grepl("Tie probability",output,fixed=TRUE)))
}
stopifnot(!any(render(99L)),identical(unname(render(100L)),c(TRUE,FALSE)),
          all(render(100L,"overview")),!any(render(100L,"network")),
          identical(unname(render(15L,"matrix")),c(FALSE,TRUE)))

# Computing a layout itself must keep the caller's RNG state.
set.seed(193)
rng <- .Random.seed
g <- igraph::make_ring(8)
xy <- BayesSBM:::.atlas_coordinates(g,NULL)
stopifnot(all(is.finite(xy)),identical(xy,BayesSBM:::.atlas_coordinates(g,NULL)),
          identical(rng,.Random.seed),
          all(BayesSBM:::.atlas_coordinates(igraph::make_empty_graph(1),NULL)==0))
