library(BayesSBM)

# A named collection retains the requested order and reproduces each scalar
# call, including the evidence from empty-cluster draws and a non-default common Dirichlet shape.
edge <- igraph::graph_from_edgelist(matrix(1:2,nrow=1),directed=TRUE)
counts <- c(3L,2L)
n0 <- .5
fits <- ClustSBM(edge,G=counts,n0=n0,a0=2,seed=28,
                      iterations=50,burnin=10)
stopifnot(identical(names(fits),as.character(counts)))
for (i in seq_along(counts)) {
  f <- fits[[as.character(counts[i])]]
  single_output <- capture.output(
    single <- ClustSBM(edge,G=counts[i],n0=n0,a0=2,
                       seed=28,iterations=50,burnin=10,progress=FALSE))
  stopifnot(length(single_output)==0L)
  fields <- c("clusterList","lps","membership","membership_draws",
              "membership_matrix","log_marginal_likelihood")
  stopifnot(inherits(f,"BayesSBM_fit"),identical(f[fields],single[fields]),
            is.finite(f$log_marginal_likelihood),igraph::is_directed(f$graph),
            igraph::vcount(f$metagraph)==counts[i])
}

# All 19 default models have exact log evidence zero on a single vertex.
summary_lines <- capture.output(defaults <- ClustSBM(matrix(0,1,1),n0=.7,iterations=3, burnin=0))
stopifnot(identical(summary_lines, capture.output(probabilities(defaults))))
stopifnot(identical(names(defaults),as.character(2:20)),
          identical(unname(vapply(defaults,function(f) ncol(f$membership_matrix),integer(1))),2:20),
          all(abs(vapply(defaults,function(f) f$log_marginal_likelihood,numeric(1)))<1e-10))

for (bad in list(numeric(),c(2,NA),c(2,0),c(2,2.5))) {
  stopifnot(inherits(try(ClustSBM(edge,G=bad),silent=TRUE),"try-error"))
}

# Auto-printing must stay compact while returning the complete object invisibly.
for (object in list(defaults, defaults[["2"]])) {
  lines <- capture.output(result <- withVisible(print(object)))
  stopifnot(length(lines) <= 5L, !result$visible, identical(result$value, object))
}
# Print and plot must select the same model, including reversed input order.
fits[[1]]$log_marginal_likelihood <- -10
fits[[2]]$log_marginal_likelihood <- -4
stopifnot("Optimal number of clusters: 2" %in% capture.output(print(fits)))
pdf(tempfile())
stopifnot(identical(plot_metagraph(fits, 3), fits[["3"]]),
          identical(plot_metagraph(fits, G=2), fits[["2"]]),
          identical(plot_metagraph(fits[["3"]], 3), fits[["3"]]),
          inherits(try(plot_metagraph(fits, 6), silent=TRUE), "try-error"),
          inherits(try(plot_metagraph(fits, 2.5), silent=TRUE), "try-error"),
          inherits(try(plot_metagraph(fits[["3"]], 2), silent=TRUE), "try-error"))
stopifnot(identical(plot_connectivity_matrix(fits, 3),fits[["3"]]),
          identical(plot_connectivity_matrix(fits),fits[[2]]),
          inherits(try(plot_connectivity_matrix(fits, 6),silent=TRUE),"try-error"),
          identical(plot(fits), fits[[2]]),
          identical(plot_metagraph(fits, main="Selected metagraph"), fits[[2]]))
fits[[1]]$log_marginal_likelihood <- -4
stopifnot(identical(plot(fits), fits[[1]]))
fits[[1]]$log_marginal_likelihood <- NULL
partial <- capture.output(partial_plot <- plot(fits), type="message")
stopifnot(identical(partial_plot, fits[["2"]]), any(grepl("unavailable for G = 3", partial)),
          identical(suppressMessages(plot_metagraph(fits)), fits[["2"]]),
          identical(plot_metagraph(fits, 3), fits[["3"]]),
          identical(plot(fits, G=3), fits[["3"]]), identical(plot(fits, 3), fits[["3"]]),
          inherits(try(plot(fits, G=6), silent=TRUE), "try-error"),
          inherits(try(plot(fits, G=2.5), silent=TRUE), "try-error"),
          any(grepl("unavailable", capture.output(print(fits)))))
fits[[2]]$log_marginal_likelihood <- NA_real_
missing_scores <- capture.output(first_plot <- plot(fits, main="Custom title"), type="message")
stopifnot(identical(first_plot, fits[["3"]]), any(grepl("first requested fit", missing_scores)),
          identical(suppressMessages(plot_metagraph(fits)), fits[["3"]]),
          identical(plot(fits, G=2), fits[["2"]]))
invisible(dev.off())

# Burn-in may exceed the requested number of retained draws.
quiet_fit <- capture.output(short <- ClustSBM(edge, G=counts, iterations=3L, burnin=10L,
                                              estimate_evidence=FALSE))
stopifnot(!length(quiet_fit))
for (fit in short) stopifnot(length(fit$clusterList)==3L, length(fit$lps)==3L)

# Explicit progress reaches completion after evidence, even for a scalar fit.
quiet <- capture.output(reference <- ClustSBM(edge, G=2, iterations=20, burnin=5,
                                              progress=FALSE), type="message")
rng <- .Random.seed
shown <- capture.output(visible_fit <- ClustSBM(edge, G=2, iterations=20, burnin=5,
                                                progress=TRUE), type="message")
stopifnot(!length(quiet), any(grepl("Gibbs sampling",shown)),
          any(grepl("Estimating marginal likelihood",shown)), any(grepl("100%  Done",shown)),
          identical(visible_fit[fields],reference[fields]), identical(.Random.seed,rng))

# For symmetric priors, the adjacent-model baseline must equal the reported
# lower-model evidence, regardless of whether it was requested first or last.
for (order in list(2:4, 4:2)) {
  series <- ClustSBM(edge, G=order, iterations=50, burnin=10)
  for (k in 3:4) {
    upper <- series[[as.character(k)]]
    lower <- series[[as.character(k-1L)]]
    empty <- vapply(upper$clusterList, function(z) k-length(unique(c(z))), integer(1))
    delta <- log((k-1)/(k-1+igraph::vcount(edge))) - log(mean(empty)/k)
    if (upper$evidence_comparison$method=="Nobile")
      stopifnot(isTRUE(all.equal(upper$log_marginal_likelihood,
                               lower$log_marginal_likelihood+delta)))
  }
}
