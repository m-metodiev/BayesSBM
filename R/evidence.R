#' Identify reusable evidence by prior shapes and initialization
#'
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param custom_start Whether the current model uses a user-supplied starting allocation.
#' @return A scalar cache key encoding the exact floating-point shapes.
#' @noRd
.evidence_key <- function(alpha,custom_start) paste(c(custom_start,sprintf("%a",alpha)),collapse="/")

#' Resolve the evidence estimate and any adjacent-model recursion
#'
#' Follow only the lower models required by the observed empty labels. Once a
#' baseline is known, propagate the ratios back up and cache each scalar result.
#'
#' @param fit Selected raw fit, or NULL for an auxiliary model.
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param sample_lower Callback taking the remaining Dirichlet shapes and sampling the lower
#'   model.
#' @param cache Mutable environment holding evidence and comparison diagnostics by model key.
#' @param custom_start Whether the current model uses a user-supplied starting allocation.
#' @return Natural log marginal likelihood, with intermediate model estimates cached.
#' @noRd
.log_evidence <- function(fit,net,alpha,a0,seed,sample_lower,
                          cache=new.env(parent=emptyenv()),custom_start=FALSE) {
  path <- list()
  repeat {
    key <- .evidence_key(alpha,custom_start)
    if (exists(key,cache,inherits=FALSE)) {
      value <- cache[[key]]
      break
    }
    if (is.null(fit) && length(alpha)>1L) fit <- sample_lower(alpha)
    step_seed <- if (is.null(fit$selected_chain)) seed else fit$chain_modes$seed[fit$selected_chain]
    step <- if (!is.null(fit$worker_log_evidence)) list(logZ=fit$worker_log_evidence) else
      .model_evidence(fit,net,alpha,a0,step_seed)
    if (!is.null(step$comparison)) cache$comparisons[[key]] <- step$comparison
    if (is.null(step$lower)) {
      value <- step$logZ
      cache[[key]] <- value
      break
    }
    path[[length(path)+1L]] <- list(key=key,log_ratio=step$log_ratio)
    alpha <- step$lower
    custom_start <- FALSE
    fit <- NULL
  }
  for (link in rev(path)) {
    value <- value+link$log_ratio
    cache[[link$key]] <- value
  }
  value
}

#' Memoize the two allocation matrices revisited by THAMES
#'
#' The general THAMES routine revisits the same relabelled and uniform samples
#' at each threshold. Keep their scores while these two matrices fit in 32 MiB.
#'
#' @param score Function returning a log joint score per input row.
#' @return A scoring function with the same argument and result as score.
#' @noRd
.cache_scores <- function(score) {
  matrices <- scores <- vector("list",2L)
  next_slot <- 1L
  function(z) {
    for (j in 1:2) if (identical(z,matrices[[j]])) return(scores[[j]])
    value <- score(z)
    if (length(z)<=2^21) {
      matrices[[next_slot]] <<- z
      scores[[next_slot]] <<- value
      next_slot <<- 3L-next_slot
    }
    value
  }
}

#' Stack retained allocations for THAMES
#'
#' @param samples List of retained zero-based allocations in sweep order.
#' @return Matrix with one row per draw and one column per fitted vertex.
#' @noRd
.allocation_matrix <- function(samples) {
  draws <- allocation_matrix_cpp(samples)
  if (is.null(draws)) do.call(rbind,samples) else draws
}

#' Estimate evidence for one model or request its Nobile baseline
#'
#' @param fit Selected raw chain for this model. May be NULL for the exact one-cluster model.
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @return List with logZ, or with lower Dirichlet shapes and log_ratio. Empty-cluster
#'   comparisons also carry method and variance diagnostics.
#' @noRd
.model_evidence <- function(fit,net,alpha,a0,seed) {
  n <- nrow(net$A)
  G <- length(alpha)
  if (G==1L) {
    logZ <- log_posterior_cpp(.prepared_network(net),1L,matrix(0,1L,n),alpha,a0,net$directed)
    return(list(logZ=logZ))
  }

  # A constant, fully occupied binary chain gives a singleton truncation set.
  # The uniform sample is deterministic. Score its only allocation once and
  # retain the THAMES (hits+1)/(S+2) correction and label factorial.
  S <- length(fit$clusterList)
  if (G==2L && alpha[1L]==alpha[2L] && S>=4L && length(fit$empty)==2L &&
      all(fit$empty==0L) && length(fit$lps)==S && is.finite(fit$lps[1L]) &&
      repeated_allocation_cpp(fit$clusterList) && all(fit$lps==fit$lps[1L])) {
    held <- fit$lps[1L]
    allocation <- matrix(fit$clusterList[[1L]],nrow=1L)
    uniform <- log_posterior_cpp(.prepared_network(net),G,allocation,alpha,a0,net$directed)
    hits <- if (uniform>=held-1e-10) as.double(S) else 0
    inverse <- -held-lfactorial(2L)-log((hits+1)/(as.double(S)+2))
    return(list(logZ=-inverse))
  }

  draws <- NULL
  if (is.null(fit$empty)) {
    # Older samples can lack the per-label counts. Recover their frequencies
    # from the saved allocations and retain the labels if Nobile needs them.
    draws <- if (G<n) occupied_labels_cpp(fit$clusterList,G) else .allocation_matrix(fit$clusterList)
    empty <- vapply(seq_len(G)-1L,function(h) mean(rowSums(draws==h)==0),numeric(1))
    if (G<n && !any(empty>0)) draws <- NULL
  } else {
    empty <- fit$empty/S
  }
  # Score one allocation or a batch in the vertex order used by the retained chain.
  logpost <- function(z) {
    labels <- if (is.null(dim(z))) matrix(z,nrow=1L) else as.matrix(z)
    log_posterior_cpp(.prepared_network(net),G,labels,alpha,a0,net$directed)
  }
  if (!any(empty>0)) {
    if (S<4L) stop("too few retained draws for split-sample estimation")
    if (all(alpha==alpha[1L])) {
      if (is.null(draws)) draws <- .allocation_matrix(fit$clusterList)
      log_inv <- if (G==2L) .binary_thames(draws,fit$lps,logpost,seed)
      if (is.null(log_inv))
        log_inv <- thamesblock::thamesblock(G,.cache_scores(logpost),draws,split=TRUE,seed=seed)$log_zhat_inv
    } else {
      # ChibPartition averages inverse *labelled* masses over the pivot's
      # orbit. With all groups occupied this orbit has exactly G! elements,
      # including when their Dirichlet shapes differ. Duplicating one vertex
      # keeps partition equality intact and makes ARI defined for singletons.
      samples <- fit$clusterList
      scores <- fit$lps
      if (length(scores)==S && is.finite(scores[1L]) &&
          repeated_allocation_cpp(samples) && all(scores==scores[1L])) {
        # Every orbit indicator and relative inverse mass is exactly one.
        samples <- samples[1L]
        scores <- scores[1L]
      }
      partitions <- lapply(samples,function(z) c(z,z[1L]))
      log_inv <- thamesblock::ChibPartition(scores,partitions,G)
    }
    if (length(log_inv)!=1L || !is.finite(log_inv))
      stop("Evidence estimator returned no finite estimate; try more retained draws")
    return(list(logZ=-as.numeric(log_inv)))
  }

  # Dropping label h relates G to the model with exactly alpha[-h].
  # Only labels with the same Dirichlet shape have exchangeable empty events.
  h <- which.max(empty)
  exchangeable <- alpha==alpha[h]
  fractions <- if (all(exchangeable) && length(fit$occupied)==S) (G-fit$occupied)/G else
    vapply(fit$clusterList,function(z) mean(tabulate(as.integer(z)+1L,G)[exchangeable]==0L),
           numeric(1))
  p0 <- mean(fractions)
  direct <- .empty_thames(fit$clusterList,fit$lps,alpha,logpost,seed)
  p0_variance <- .log_mean_variance(fractions)
  identity <- p0_variance < direct$variance
  comparison <- list(method=if (identity) "Nobile" else "THAMES",p0=p0,
                     p0_log_variance=p0_variance,thames_log_variance=direct$variance)
  if (!identity) {
    if (!is.finite(direct$logZ)) stop("too few informative retained draws to compare evidence estimates")
    return(list(logZ=direct$logZ,comparison=comparison))
  }
  remaining <- alpha[-h]
  if (is.null(draws)) draws <- nobile_presence_cpp(fit$empty,S)
  # The Nobile routine pools all labels and uses its last Dirichlet shape as h.
  delta <- thamesblock::compute_nobile_identity(0,draws,c(remaining,alpha[h]),n)
  pooled <- mean(empty)
  log_prior_empty <- lbeta(sum(remaining)+n,alpha[h])-lbeta(sum(remaining),alpha[h])
  expected <- log_prior_empty-log(pooled)
  if (!isTRUE(all.equal(delta,expected,tolerance=1e-9)))
    stop("Nobile estimate disagrees with the empty-label identity")
  list(lower=remaining, log_ratio=delta+(log(pooled)-log(p0)),comparison=comparison)
}
