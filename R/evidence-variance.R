#' Estimate the Monte Carlo variance of a log mean
#'
#' Relative variance of a Monte Carlo mean, equivalently its first-order
#' log-scale variance. Use the AR(1) adjustment of Metodiev et al., App. B.1.
#'
#' @param x Nonnegative per-draw contributions in chronological order.
#' @return AR(1)-adjusted delta-method variance. Returns infinity with fewer than two draws
#'   or no positive mass.
#' @noRd
.log_mean_variance <- function(x) {
  if (length(x)<2L || !any(x>0)) return(Inf)
  variance <- stats::var(x)
  if (variance==0) return(0)
  phi <- stats::ar(x,order.max=1L)$partialacf[1L]
  variance/(length(x)*mean(x)^2*(1-phi)^2)
}

#' Compare density cutoffs using held-out reciprocal weights
#'
#' Constants common to the reciprocal weights cancel in the relative variance.
#' Scale separately within each cutoff, including misses as zero contributions.
#'
#' @param held Collapsed log joint scores on the held-out half, in sweep order.
#' @param train Collapsed log joint scores on the training half.
#' @param multiplicity Number of accepted relabellings per held-out draw, including zeros.
#' @param uniform Log joint scores of uniform draws from the training box.
#' @param log_volume Log cardinality of one box before imposing the score cutoff.
#' @param log_orbit Log symmetry factor for the boxes or permutations being averaged.
#' @param singleton Whether the box contains just one allocation with known score.
#' @return List of logZ and its estimated log-scale variance at the best supported cutoff.
#' @noRd
.thames_comparison <- function(held,train,multiplicity,uniform,log_volume,log_orbit,
                               singleton=FALSE) {
  best <- list(logZ=NA_real_,variance=Inf)
  limits <- unique(stats::quantile(train,(10:0)/10,names=FALSE)-1e-10)
  for (limit in limits) {
    hit <- multiplicity>0 & held>=limit
    if (!any(hit)) next
    log_weight <- log(multiplicity[hit])-held[hit]
    shift <- max(log_weight)
    weight <- numeric(length(held))
    weight[hit] <- exp(log_weight-shift)
    variance <- .log_mean_variance(weight)
    if (variance < best$variance) {
      fraction <- if (singleton) as.numeric(uniform[1L]>=limit) else
        (sum(uniform>=limit)+1)/(length(uniform)+2)
      if (fraction>0) best <- list(logZ=log_volume+log_orbit+log(fraction)-
                                     shift-log(mean(weight)),variance=variance)
    }
  }
  best
}

#' Estimate evidence directly from draws with empty labels
#'
#' A split-sample THAMES box for empty labels. A singleton row anchors its
#' target label. Make the other targets interchangeable within each prior
#' class so the orbit is a disjoint union of boxes with known multiplicity.
#'
#' @param samples List of retained zero-based allocations in sweep order.
#' @param scores Collapsed log joint mass for each allocation, in draw order.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param logpost Function scoring rows of an allocation matrix on the collapsed log joint
#'   scale.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @return List of logZ and variance. An unsupported estimate has missing logZ and infinite
#'   variance.
#' @noRd
.empty_thames <- function(samples,scores,alpha,logpost,seed) {
  S <- length(samples)
  if (S<4L) return(list(logZ=NA_real_,variance=Inf))
  if (is.null(seed))
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max,1L))
  if (length(scores)!=S) scores <- logpost(.allocation_matrix(samples))
  n <- length(samples[[1L]])
  G <- length(alpha)
  if (G==2L && alpha[1L]==alpha[2L]) {
    draws <- .allocation_matrix(samples)
    result <- .binary_thames(draws,scores,logpost,seed,comparison=TRUE)
    if (!is.null(result)) return(result)
  }
  train <- seq_len(S%/%2L)
  test <- seq.int(length(train)+1L,S)
  aligned <- .align_ecr(samples[train],samples[[train[which.max(scores[train])]]],alpha)
  nodes <- seq_len(n)
  allowed <- matrix(FALSE,n,G)
  for (z in aligned) allowed[cbind(nodes,as.integer(z)+1L)] <- TRUE
  fixed <- which(rowSums(allowed)==1L)
  targets <- max.col(allowed[fixed,,drop=FALSE],ties.method="first")
  reps <- !duplicated(targets)
  anchors <- targets[reps]
  representatives <- fixed[reps]
  classes <- split(seq_len(G),match(alpha,unique(alpha)))
  log_orbit <- 0
  for (group in classes) {
    free <- setdiff(group,anchors)
    log_orbit <- log_orbit+lfactorial(length(group))-lfactorial(length(free))
    if (length(free)>1L) allowed[,free] <- rowSums(allowed[,free,drop=FALSE])>0
  }
  # Test membership in the union of truncation boxes under allowed label permutations.
  contains <- function(z) {
    labels <- as.integer(z)+1L
    observed <- labels[representatives]
    if (anyDuplicated(observed) || any(alpha[observed]!=alpha[anchors])) return(FALSE)
    mapping <- integer(G)
    mapping[observed] <- anchors
    for (group in classes) mapping[setdiff(group,observed)] <- setdiff(group,anchors)
    all(allowed[cbind(nodes,mapping[labels])])
  }
  hit <- vapply(samples[test],contains,logical(1))
  if (!any(hit)) return(list(logZ=NA_real_,variance=Inf))
  choices <- lapply(nodes,function(i) which(allowed[i,])-1L)
  sizes <- lengths(choices)
  base <- vapply(choices,`[`,integer(1),1L)
  variable <- which(sizes>1L)
  uniform <- if (!length(variable)) logpost(matrix(base,nrow=1L)) else
    withr::with_seed(seed,{
      # Bound the transient uniform sample even for large networks.
      batch <- max(1L,min(S,as.integer(1e6/n)))
      values <- numeric(S)
      for (start in seq.int(1L,S,by=batch)) {
        rows <- seq.int(start,min(S,start+batch-1L))
        count <- length(rows)
        z <- matrix(base,count,n,byrow=TRUE)
        for (i in variable) z[,i] <- choices[[i]][sample.int(sizes[i],count,replace=TRUE)]
        values[rows] <- logpost(z)
      }
      values
    })
  .thames_comparison(scores[test],scores[train],hit,uniform,sum(log(sizes)),
                     log_orbit,singleton=!length(variable))
}
