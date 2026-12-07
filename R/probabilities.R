#' Posterior probabilities for the fitted cluster counts
#'
#' @param fits A collection returned by `ClustSBM()`, a list of fits from
#'   that collection, or a single fit. Supply one fit per cluster count.
#' @param prior Optional prior weights on the cluster counts. The default
#'   assigns equal weight to each fitted count. Supply a numeric vector in fit
#'   order, a vector named by cluster count, or a function that takes the
#'   vector of fitted counts and returns weights. Weights can be unnormalized.
#'   Zero excludes a count. A named vector may also cover counts outside
#'   the fitted set.
#' @param log_prior Alternatively, supply log prior weights in the same
#'   formats as `prior`. Use `-Inf` for zero mass.
#' @return Invisibly returns a data frame in fit order with columns `G` and
#'   `posterior_probability` (unrounded probabilities on the 0–1 scale).
#'   The call prints up to three counts in descending order of posterior
#'   probability, with percentages rounded to two decimal places.
#' @details For each count the posterior weight is its marginal likelihood
#'   times its prior weight. The function uses stored log marginal likelihoods
#'   and normalizes on the log scale. Every count with positive prior weight
#'   requires a finite evidence estimate. Changing the prior on the number of
#'   clusters does not require refitting the models.
#' @examples
#' fits <- ClustSBM(igraph::make_ring(6), G = 1:3, iterations = 100, burnin = 20)
#' probabilities(fits)
#' probabilities(fits, prior = function(G) dpois(G, lambda = 5))
#' probabilities(fits, prior = c("1" = 0.2, "2" = 0.5, "3" = 0.3))
#' @seealso [ClustSBM()]
#' @md
#' @export
probabilities <- function(fits, prior = NULL, log_prior = NULL) {
  if (inherits(fits, "BayesSBM_fit")) fits <- list(fits)
  if (!is.list(fits) || !length(fits) ||
      !all(vapply(fits, inherits, logical(1), "BayesSBM_fit")))
    stop("Supply a ClustSBM fit or a collection of fits.")
  G <- unname(vapply(fits, function(fit) igraph::vcount(fit$metagraph), numeric(1)))
  if (anyDuplicated(G)) stop("Supply one fit per distinct cluster count.")

  if (!is.null(prior) && !is.null(log_prior))
    stop("Supply either prior or log_prior.")
  weights <- if (is.null(log_prior)) prior else log_prior
  if (is.null(weights)) weights <- rep(1, length(G))
  if (is.function(weights)) weights <- weights(G)
  if (!is.numeric(weights) || !is.null(dim(weights)))
    stop("Prior weights must be a numeric vector.")
  if (!is.null(names(weights))) {
    index <- match(as.character(G), names(weights))
    if (anyDuplicated(names(weights)) || anyNA(index))
      stop("Name prior weights by cluster count, with one entry for each fitted G.")
    weights <- unname(weights[index])
  }
  if (length(weights) != length(G)) stop("Supply one prior weight per fitted G.")
  if (is.null(log_prior)) {
    if (any(!is.finite(weights) | weights < 0))
      stop("Prior weights must be finite and nonnegative.")
    weights <- log(weights)
  } else if (anyNA(weights) || any(weights == Inf)) {
    stop("Log prior weights must be finite or -Inf.")
  }
  supported <- is.finite(weights)
  if (!any(supported)) stop("At least one fitted G must have positive prior weight.")
  evidence <- unname(.fit_log_evidence(fits))
  missing <- supported & !is.finite(evidence)
  if (any(missing))
    stop("A finite log marginal likelihood is required for G = ",
         paste(G[missing], collapse = ", "), ". Fit with estimate_evidence = TRUE.")

  # Subtract the largest supported log weight before exponentiating.
  normalize <- function(x) {
    relative <- exp(x - max(x))
    relative / sum(relative)
  }
  posterior <- numeric(length(G))
  # Remove the common evidence offset before adding log prior odds.
  scores <- evidence[supported] - max(evidence[supported])
  log_weights <- weights[supported] - max(weights[supported])
  posterior[supported] <- normalize(scores + log_weights)
  result <- data.frame(G = as.integer(G), posterior_probability = posterior)
  top <- order(-posterior, G)[seq_len(min(3L, length(G)))]
  summary <- data.frame(G = result$G[top],
                        posterior_probability = sprintf("%.2f%%", 100 * posterior[top]))
  prior_label <- if (all(weights == weights[1L])) "a uniform prior" else "the supplied prior"
  cat(sprintf("The most likely number of clusters, assuming %s, is %d.\n",
              prior_label, summary$G[1L]))
  print(summary, row.names = FALSE)
  invisible(result)
}
