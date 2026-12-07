#' Print a compact summary of a stochastic block model fit
#'
#' A single fit reports the numbers of nodes, clusters and retained draws, followed
#' by the names of the stored components. A collection reports the maximum fitted
#' cluster count and, when all log marginal likelihoods are finite, the count
#' with highest posterior probability under a uniform prior.
#'
#' @param x A single fit or collection returned by \code{ClustSBM()}.
#' @param ... Additional arguments passed by the print generic. Currently unused.
#' @return The supplied object, invisibly.
#' @seealso \code{\link{probabilities}}
#' @examples
#' fit <- ClustSBM(igraph::make_ring(5), 2, iterations = 10, burnin = 2,
#'                 estimate_evidence = FALSE)
#' print(fit)
#' @export
print.BayesSBM_fit <- function(x, ...) {
  cat("BayesSBM fit\n")
  cat("Nodes:", length(x$membership), "\n")
  if (!is.null(x$metagraph)) cat("Fitted clusters:", igraph::vcount(x$metagraph), "\n")
  cat("Retained draws:", length(x$clusterList), "\n")
  cat("Available components:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

#' Extract one log marginal likelihood per fit
#'
#' @param fits Collection of fits in requested cluster-count order.
#' @return Numeric vector in fit order, with NA for unavailable estimates.
#' @noRd
.fit_log_evidence <- function(fits) {
  vapply(fits, function(fit) {
    score <- fit[["log_marginal_likelihood"]]
    if (length(score) == 1L) score else NA_real_
  }, numeric(1))
}

#' Find the preferred model when every evidence estimate is available
#'
#' @param fits Collection of fits in requested cluster-count order.
#' @return One-based index of the first maximum, or NA if the comparison is incomplete.
#' @noRd
.optimal_fit_index <- function(fits) {
  scores <- .fit_log_evidence(fits)
  if (!length(scores) || any(!is.finite(scores))) return(NA_integer_)
  which.max(scores)
}

#' Print the model-selection summary for a collection of fits
#'
#' @rdname print.BayesSBM_fit
#' @export
print.BayesSBM_fits <- function(x, ...) {
  counts <- as.integer(names(x))
  if (length(counts)) {
    cat("BayesSBM fits for a maximum of", max(counts), "clusters\n")
    best <- .optimal_fit_index(x)
    if (is.na(best)) {
      cat("Optimal number of clusters unavailable (incomplete marginal likelihood estimates).\n")
    } else {
      cat("Optimal number of clusters:", paste0(counts[best], "\n"))
    }
    cat(sprintf('For one fit, use fit[["%d"]].\n', counts[1L]))
  }
  invisible(x)
}
