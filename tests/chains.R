library(BayesSBM)

# Compare retained draws per chain with the node count, even when burn-in
# or the total draws across all chains would exceed that count.
check_draw_warning <- function(input, draws) {
  warnings <- character()
  fits <- withCallingHandlers(
    ClustSBM(input, G=1:2, init="RANDOM", iterations=draws, burnin=10,
             chains=2, estimate_evidence=FALSE),
    warning=function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  stopifnot(all(vapply(fits, function(fit) length(fit$clusterList), integer(1)) == draws))
  warnings
}
ring <- igraph::make_ring(6, directed=TRUE)
for (input in list(ring, igraph::as_adjacency_matrix(ring, sparse=FALSE))) {
  short <- check_draw_warning(input, 5)
  stopifnot(length(short)==1L, grepl("5 retained posterior draws per chain", short, fixed=TRUE),
            grepl("6 nodes", short, fixed=TRUE), grepl("iterations = 6", short, fixed=TRUE),
            !length(check_draw_warning(input, 6)), !length(check_draw_warning(input, 7)))
}

# Independently rerun each seed and compare the selected allocations, including
# the relabelled parameter draws for the uncollapsed kernel.
for (directed in c(FALSE, TRUE)) for (sampler in c("collapsed", "uncollapsed")) {
  args <- list(Y=igraph::make_ring(9, directed=directed), G=3L, iterations=12,
               burnin=4, init="RANDOM", sampler=sampler, estimate_evidence=FALSE)
  seeds <- 31:34
  reference <- lapply(seeds, function(s) do.call(ClustSBM, c(args, list(seed=s))))
  result <- do.call(ClustSBM, c(args, list(seed=seeds[1], chains=length(seeds))))
  maxima <- vapply(reference, function(fit) max(fit$lps), numeric(1))
  best <- which.max(maxima)
  fields <- c("lps","clusterList","membership","membership_matrix","parameters")
  stopifnot(identical(result$selected_chain, best),
            identical(result$chain_modes$seed, seeds),
            identical(result$chain_modes$max_lps, maxima),
            identical(result[fields], reference[[best]][fields]))
}

# Each Nobile step must use the selected draws for this G and the selected
# baseline for G-1, even when the baseline is only fitted as an auxiliary model.
edge <- igraph::make_ring(3, directed=TRUE)
args <- list(Y=edge, chains=3, seed=13L, iterations=35, burnin=5)
series <- do.call(ClustSBM, c(args, list(G=5:1)))
for (g in 4:5) {
  upper <- series[[as.character(g)]]
  lower <- series[[as.character(g-1L)]]
  vacancies <- vapply(upper$clusterList, function(z) g-length(unique(c(z))), integer(1))
  delta <- log((g-1)/(g-1+igraph::vcount(edge))) - log(mean(vacancies)/g)
  single <- do.call(ClustSBM, c(args, list(G=g)))
  if (upper$evidence_comparison$method=="Nobile")
    stopifnot(isTRUE(all.equal(upper$log_marginal_likelihood,lower$log_marginal_likelihood+delta)))
  stopifnot(identical(upper$log_marginal_likelihood,single$log_marginal_likelihood),
            identical(upper$evidence_comparison,single$evidence_comparison))
}
stopifnot(identical(series[["1"]]$selected_chain, 1L))
for (invalid in list(0, -1, 1.5, NA, c(1,2))) {
  stopifnot(inherits(try(ClustSBM(edge,G=1,chains=invalid), silent=TRUE), "try-error"))
}

# With one vertex
# the first chain wins every tied mode, but the final RNG is the last chain's.
g <- igraph::make_empty_graph(1)
for (sampler in c("collapsed","uncollapsed")) {
  args <- list(Y=g,init="RANDOM",seed=43L,chains=3L,sampler=sampler,progress=FALSE,
               iterations=60L,burnin=12L,n0=.3,a0=.7)
  fits <- do.call(ClustSBM,c(args,list(G=5:2)))
  endpoint <- .Random.seed
  for (k in 5:2) {
    one <- do.call(ClustSBM,c(args,list(G=k)))
    f <- fits[[as.character(k)]]
    fields <- setdiff(names(one),c("graph","metagraph"))
    stopifnot(identical(names(f),names(one)),identical(f[fields],one[fields]),
              identical(f$selected_chain,1L))
  }
  invisible(do.call(ClustSBM,c(args,list(G=2L,estimate_evidence=FALSE))))
  stopifnot(identical(endpoint,.Random.seed))
}

# The optional native checkpoint identifies the allocation-only RNG state.
# Saving it must also preserve the final parameter draw and its RNG endpoint.
A <- matrix(c(0,1,0,0),2)
run <- function(keep,checkpoint=FALSE) {
  set.seed(341)
  out <- BayesSBM:::gibbs_cpp(A,3L,12L,c(0L,1L),c(.5,1,2),.7,TRUE,5L,NULL,
                              FALSE,keep,checkpoint)
  list(fit=out,seed=.Random.seed)
}
lower <- run(FALSE)
full <- run(TRUE)
both <- run(TRUE,TRUE)
stopifnot(identical(lower$seed,both$fit$allocation_rng))
both$fit$allocation_rng <- NULL
stopifnot(identical(full,both))
