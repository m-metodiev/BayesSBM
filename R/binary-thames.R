#' Evaluate split-sample THAMES for two exchangeable labels
#'
#' The first half of the chain defines the truncation set. The second half
#' supplies the reciprocal weights. The same uniform sample serves all cutoffs.
#' NULL asks the caller to use the general THAMES implementation.
#'
#' @param draws Draw-by-node allocation matrix with zero-based labels.
#' @param scores Collapsed log joint mass for each allocation, in draw order.
#' @param logpost Function scoring rows of an allocation matrix on the collapsed log joint
#'   scale.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param comparison Whether to return log evidence and its variance for comparison with
#'   Nobile.
#' @return Log reciprocal evidence by default, or logZ and its variance in comparison mode.
#'   NULL requests the general estimator.
#' @noRd
.binary_thames <- function(draws, scores, logpost, seed, comparison=FALSE) {
  S <- nrow(draws)
  n <- ncol(draws)
  if (length(scores)!=S || !all(is.finite(scores))) return(NULL)
  pivot <- draws[which.max(scores),]
  matches <- binary_matches_cpp(draws,pivot,seq_len(n),0L)
  flip <- matches < n/2
  ties <- which(matches==n/2)
  if (length(ties)) {
    # This case previously used the full reference routine, which rescored
    # the original sample before choosing its pivot. Preserve that convention.
    checked <- logpost(draws)
    if (!identical(as.numeric(checked),as.numeric(scores))) {
      if (comparison) return(.binary_thames(draws,checked,logpost,seed,comparison=TRUE))
      return(NULL)
    }
    # With a fixed binary pivot and number of matches, the draw's number of
    # ones determines the entire 2x2 overlap table. Ask ECR once per table.
    sizes <- rowSums(draws[ties,,drop=FALSE])
    representatives <- !duplicated(sizes)
    tied_draws <- draws[ties[representatives],,drop=FALSE]
    perm <- label.switching::ecr(pivot+1L,tied_draws+1L,2L)$permutations
    flip[ties] <- perm[match(sizes,sizes[representatives]),1L]==2L
  }
  if (any(flip)) {
    draws[flip,] <- 1L-draws[flip,,drop=FALSE]
    scores[flip] <- logpost(draws[flip,,drop=FALSE])
  }

  train <- seq_len(S %/% 2L)
  test <- seq.int(length(train)+1L,S)
  training_scores <- scores[train]
  profile <- binary_training_cpp(draws,order(-training_scores))
  first <- profile$first
  first_prob <- profile$count/length(train)
  other_prob <- (length(train)-profile$count)/length(train)
  change <- profile$change
  last <- length(train)
  if (sum(log(first_prob)) > log(20/S)) {
    ranks <- sort(unique(c(1L,change[is.finite(change)])))
    variance <- vapply(ranks,function(rank) {
      free <- change <= rank
      inverse <- 1/first_prob
      inverse[free] <- inverse[free] + 1/other_prob[free]
      sum(log(inverse)) - 2*sum(log(1L+free))
    },numeric(1))
    last <- ranks[which.min(variance)]
  }

  free <- change <= last
  variable <- which(free)
  # Sample one free binary coordinate for every uniform draw using its column seed.
  draw_column <- function(i) {
    column_seed <- as.double(seed)+i
    if (length(column_seed) && column_seed>.Machine$integer.max)
      column_seed <- column_seed%%(.Machine$integer.max+1.0)
    withr::with_seed(column_seed, sample(c(first[i],1L-first[i]),S,replace=TRUE))
  }
  if (length(variable) <= min(20L,floor(log2(S)))) {
    # A binary key identifies the entire allocation because all other nodes
    # are fixed. Score each sampled key once, then restore draw multiplicity.
    key <- integer(S)
    for (j in seq_along(variable)) {
      i <- variable[j]
      key <- bitwOr(key,bitwShiftL(as.integer(draw_column(i) != first[i]),j-1L))
    }
    keys <- unique(key)
    uniform <- matrix(first,length(keys),n,byrow=TRUE)
    for (j in seq_along(variable)) {
      i <- variable[j]
      flip_rows <- bitwAnd(keys,bitwShiftL(1L,j-1L)) != 0L
      uniform[flip_rows,i] <- 1L-first[i]
    }
    uniform_scores <- logpost(uniform)[match(key,keys)]
  } else {
    uniform <- matrix(first,S,n,byrow=TRUE)
    for (i in variable) uniform[,i] <- draw_column(i)
    uniform_scores <- logpost(uniform)
  }
  fixed <- which(!free)
  # Count the identity and swapped labellings that agree at every fixed node.
  hits <- binary_matches_cpp(draws,first,fixed,length(train))
  multiplicity <- (hits==length(fixed)) + (hits==0L)
  if (!any(multiplicity)) return(NULL)
  held <- scores[test]
  if (comparison)
    return(.thames_comparison(held,training_scores,multiplicity,uniform_scores,
                              sum(log(1L+free)),lfactorial(2L),singleton=(n==1L && !length(variable))))
  if (diff(range(held)) >= log(.Machine$double.xmax)) return(NULL)

  thresholds <- unique(stats::quantile(training_scores,1-(10:0)/10,names=FALSE)-1e-10)
  log_volume <- sum(log(1L+free))
  center <- max(held[multiplicity>0L])
  # Stricter cutoffs above this score have zero inverse mass in the held-out sample.
  thresholds <- thresholds[thresholds<=center]
  if (!length(thresholds)) return(NULL)
  mass <- exp((center-held)*(multiplicity>0L))*multiplicity
  weights <- exp((max(held)-held)*(multiplicity>0L))*multiplicity
  estimates <- errors <- numeric(length(thresholds))
  constant <- stats::var(held)<1e-10
  for (j in seq_along(thresholds)) {
    limit <- thresholds[j]
    keep <- held >= limit
    log_size <- log_volume + log((sum(uniform_scores>=limit)+1)/(S+2))
    estimates[j] <- log(mean(mass*keep))-center-lfactorial(2L)-log_size
    v <- weights*keep
    variance <- stats::var(v)
    if (constant) errors[j] <- 0
    else if (!is.finite(variance) || variance==0) errors[j] <- Inf
    else {
      phi <- stats::ar(v,order.max=1)$partialacf[1]
      errors[j] <- stats::sd(v)/((1-phi)*sqrt(length(v))*mean(v))
    }
  }
  # Preserve the strictest cutoff on tied standard errors.
  valid <- rev(which(is.finite(estimates)))
  if (!length(valid)) return(NULL)
  best <- which.min(errors[valid])
  if (!length(best)) return(NULL)
  estimates[valid[best]]
}
