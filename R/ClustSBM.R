#' Validate a positive R integer count
#'
#' @param x Value to validate.
#' @return TRUE for a finite whole number from one through the largest R integer.
#' @noRd
.count <- function(x) length(x)==1L && is.numeric(x) && is.finite(x) &&
  x>=1 && x<=.Machine$integer.max && x==floor(x)

#' Validate a beta or Dirichlet shape
#'
#' @param x Value to validate.
#' @return TRUE for a finite positive numeric scalar.
#' @noRd
.shape <- function(x) is.numeric(x) && length(x)==1L && is.finite(x) && x>0

#' Validate a graph and determine its direction
#'
#' @param Y Simple igraph graph or square binary adjacency matrix with zero diagonal.
#' @param prepare Whether to retain native adjacency storage for reuse.
#' @return List with A and directed, plus an initialization cache when native sparse storage
#'   was prepared.
#' @noRd
.network <- function(Y,prepare=FALSE) {
  if (igraph::is_igraph(Y)) {
    if (!igraph::is_simple(Y)) stop("SBM requires a graph without loops or parallel edges")
    n <- igraph::vcount(Y)
    if (n==0) stop("SBM requires at least one vertex")
    sparse <- n>=128L && igraph::ecount(Y)<as.double(n)^2/16
    return(list(A=igraph::as_adjacency_matrix(Y, attr=NULL, sparse=sparse),
                directed=igraph::is_directed(Y)))
  }
  if (inherits(Y,"sparseMatrix") && !inherits(Y,"zMatrix")) {
    if (!inherits(Y,"dgCMatrix")) {
      Y <- methods::as(Y,"CsparseMatrix")
      Y <- methods::as(methods::as(Y,"generalMatrix"),"dMatrix")
    }
    info <- sparse_network_cpp(Y,prepare)
    net <- list(A=if (info$drop_zeros) Matrix::drop0(Y) else Y,directed=info$directed)
    if (prepare) {
      net$initial_cache <- new.env(parent=emptyenv())
      net$initial_cache$prepared <- info$prepared
      net$initial_cache$pid <- Sys.getpid()
    }
    return(net)
  }
  X <- as.matrix(Y)
  if (!is.object(X) && is.matrix(X) && typeof(X) %in% c("double","integer","logical"))
    return(list(A=X,directed=adjacency_directed_cpp(X)))
  stopifnot(nrow(X)>0L, nrow(X)==ncol(X), all(X %in% 0:1), all(diag(X)==0))
  list(A=X,directed=any(X!=t(X)))
}

#' Obtain adjacency storage local to this R process
#'
#' The cache belongs to one fit. PSOCK workers construct their own native lists.
#'
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @return A tagged native pointer, or the adjacency matrix when caching is disabled.
#' @noRd
.prepared_network <- function(net) {
  cache <- net$initial_cache
  if (is.null(cache)) return(net$A)
  if (is.null(cache$prepared) || !identical(cache$pid,Sys.getpid())) {
    cache$prepared <- prepare_network_cpp(net$A,net$directed)
    cache$pid <- Sys.getpid()
  }
  cache$prepared
}

#' Count distinct profiles up to the largest requested cut
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param both Whether to use incoming features as well as outgoing features.
#' @param cache Environment shared by initializations on this graph.
#' @return Exact number through the cache limit, or the limit as a lower bound. Records class
#'   labels when identified.
#' @noRd
.profile_count <- function(X,both,cache) {
  if (is.null(cache$distinct)) {
    # Incoming columns with distinct first or last neighbors prove that the
    # combined profiles differ. Middle entries need no inspection for this bound.
    many <- FALSE
    if (both && inherits(X,"dgCMatrix") && nrow(X)>=128L && cache$limit<=32L) {
      offsets <- X@p[seq_len(65L)]
      nonempty <- diff(offsets)>0L
      first <- (offsets[1:64]+1)[nonempty]
      last <- offsets[2:65][nonempty]
      observed <- X@x[first]!=0 & X@x[last]!=0
      keys <- as.double(X@i[first[observed]])*nrow(X)+X@i[last[observed]]
      many <- length(unique(keys))>cache$limit
    }
    cache$classes <- if (many) NULL else profile_classes_cpp(X,both,cache$limit)
    cache$distinct <- if (is.null(cache$classes)) cache$limit else max(cache$classes)+1L
  }
  cache$distinct
}

#' Reproduce ordinary K-means when every distinct profile has a center
#'
#' With one center per distinct binary profile, Hartigan-Wong's first partition
#' has zero within-cluster sum of squares. Later starts can only tie it.
#'
#' @param classes Zero-based profile class for each node, in order of first appearance.
#' @param G Number of fitted clusters.
#' @param nstart Number of K-means starts.
#' @return Zero-based cluster vector in node order.
#' @noRd
.exact_profile_start <- function(classes,G,nstart) {
  if (nstart==1L) {
    centers <- classes[sample.int(length(classes),G)]
    if (anyDuplicated(centers)) centers <- sample.int(G,G)-1L
  } else {
    centers <- sample.int(G,G)-1L
    for (i in seq.int(2L,nstart)) sample.int(G,G)
  }
  match(classes,centers)-1L
}

#' Cut a Ward tree within its zero-height merges
#'
#' At height zero hclust joins the first remaining equal pair in input order,
#' retaining the smaller index. All joins of a profile precede the next profile.
#'
#' @param cache Environment shared by initializations on this graph.
#' @param G Number of fitted clusters.
#' @return Zero-based labels with G clusters in vertex order.
#' @noRd
.zero_distance_cut <- function(cache,G) {
  classes <- cache$classes
  if (G==cache$distinct) return(classes)
  if (is.null(cache$zero_merges)) {
    order_by_profile <- order(classes,method="radix")
    cache$zero_merges <- order_by_profile[duplicated(classes[order_by_profile])]
    cache$first_vertex <- match(classes,classes)
  }
  roots <- seq_along(classes)
  joined <- cache$zero_merges[seq_len(length(roots)-G)]
  roots[joined] <- cache$first_vertex[joined]
  match(roots,unique(roots))-1L
}

#' Build or reuse the Ward tree of adjacency profiles
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param both Whether to use incoming features as well as outgoing features.
#' @param cache Environment shared by initializations on this graph.
#' @return An hclust object using Euclidean distance and Ward.D2 linkage.
#' @noRd
.ward_tree <- function(X,both,cache) {
  if (is.null(cache$tree)) {
    distances <- structure(profile_distances_cpp(X,both),Size=nrow(X),method="euclidean",class="dist")
    cache$tree <- hclust(distances,method="ward.D2")
  }
  cache$tree
}

#' Assemble selected outgoing and incoming features
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param out One-based columns of the adjacency matrix to include as outgoing features.
#' @param incoming One-based vertex indices to include as incoming features.
#' @return Dense node-by-feature matrix, with outgoing features first.
#' @noRd
.both_profiles <- function(X,out,incoming) {
  matrix <- profile_columns_cpp(X,out,incoming)
  rows <- rownames(X)
  cols <- colnames(X)
  if (!is.null(rows) || !is.null(cols)) {
    # cbind takes the first available row names and pads unnamed features.
    feature_names <- NULL
    if ((!is.null(cols) && length(out)) || (!is.null(rows) && length(incoming))) {
      feature_names <- unname(c(if (is.null(cols)) character(length(out)) else cols[out],
                                if (is.null(rows)) character(length(incoming)) else rows[incoming]))
    }
    node_names <- if (is.null(rows)) cols else rows
    kept <- if (is.null(rows)) length(incoming) else length(out)
    if (kept<nrow(X) && !inherits(X,"dgCMatrix")) node_names <- unname(node_names)
    dimnames(matrix) <- list(node_names,feature_names)
  }
  matrix
}

#' Drop all-zero features for ordinary K-means
#'
#' Hartigan-Wong sums squared coordinate differences in feature order. A
#' binary feature with no edges has a zero center in every cluster at every
#' iteration. Keep all vertices and the original order of the other features.
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param both Whether to use incoming features as well as outgoing features.
#' @param cache Environment shared by initializations on this graph.
#' @return Dense node-by-feature matrix in the original order of the retained features.
#' @noRd
.kmeans_profiles <- function(X,both,cache) {
  if (!is.null(cache$profiles) && identical(both,cache$profiles_both))
    return(cache$profiles)
  sparse <- inherits(X,"dgCMatrix")
  cols <- if (sparse) diff(X@p)>0L else colSums(X)>0
  if (both) {
    rows <- if (sparse) tabulate(X@i+1L,nrow(X))>0L else rowSums(X)>0
    profiles <- .both_profiles(X,which(cols),which(rows))
  } else {
    profiles <- as.matrix(if (all(cols)) X else X[,cols,drop=FALSE])
    storage.mode(profiles) <- "double"
  }
  # Reuse at most 16 MiB per worker for the next initialization on this graph.
  if (isTRUE(cache$reuse_profiles) && length(profiles)<=2^21) {
    cache$profiles <- profiles
    cache$profiles_both <- both
  }
  profiles
}

#' Build full profiles for dense initialization
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param both Whether to use incoming features as well as outgoing features.
#' @param cache Environment shared by initializations on this graph.
#' @return Dense matrix with nodes in rows.
#' @noRd
.full_profiles <- function(X,both,cache=NULL) {
  if (!is.null(cache$full_profiles) && identical(both,cache$full_profiles_both))
    return(cache$full_profiles)
  if (both && !is.null(cache) && (inherits(X,"dgCMatrix") ||
      (!is.object(X) && typeof(X) %in% c("double","integer","logical")))) {
    columns <- seq_len(nrow(X))
    X <- .both_profiles(X,columns,columns)
  } else {
    if (both) X <- cbind(X,if (inherits(X,"dgCMatrix")) Matrix::t(X) else t(X))
    X <- as.matrix(X)
    if (!is.null(cache) && typeof(X) %in% c("integer","logical")) storage.mode(X) <- "double"
  }
  # ClusterR trains on the full double matrix. Share it across starts when
  # its payload is at most 32 MiB per worker.
  if (isTRUE(cache$reuse_profiles) && length(X)<=2^22) {
    cache$full_profiles <- X
    cache$full_profiles_both <- both
  }
  X
}

#' Initialize dense profiles with ClusterR mini-batch K-means
#'
#' @param X Dense matrix with one node per row.
#' @param G Number of fitted clusters.
#' @param nstart Number of K-means starts.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param classes Optional profile-class indices starting at zero.
#' @param reset_seed Whether the caller will restart the seeded RNG before the Gibbs sweeps.
#' @return Zero-based cluster assignments for all rows, including repeated profiles.
#' @noRd
.mini_batch_start <- function(X,G,nstart,seed,classes,reset_seed) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max,1L)
  # Use the same initializer settings for the short trial and the full set of starts.
  train <- function(starts,steps) ClusterR::MiniBatchKmeans(X,clusters=G,batch_size=1000L,
    num_init=starts,max_iters=steps,initializer="kmeans++",tol_optimal_init=1e-6,seed=seed)
  km <- NULL
  # ClusterR 1.3.7 retains the first strictly lowest sum of squared errors,
  # both across iterations and across starts. A zero attained in the prefix
  # therefore fixes the exact centres, including their order. The caller
  # must reset the RNG before sampling to omit the unused initialization draws.
  if (reset_seed && !is.null(classes) && max(classes)+1L==G &&
      getNamespaceVersion("ClusterR")=="1.3.7" && !any(RNGkind()=="user-supplied")) {
    prefix <- tryCatch(train(1L,4L),warning=function(w) NULL,error=function(e) NULL)
    if (!is.null(prefix) && length(prefix$WCSS_per_cluster)==G &&
        isTRUE(all(prefix$WCSS_per_cluster==0))) km <- prefix
  }
  if (is.null(km)) km <- train(nstart,1000L)
  # Prediction assigns each row to its closest centre independently. Use
  # the first representative of each known profile in its original order.
  newdata <- if (is.null(classes)) X else X[!duplicated(classes),,drop=FALSE]
  labels <- suppressWarnings(stats::predict(km,newdata=newdata),classes="lifecycle_warning_deprecated")
  labels <- as.integer(labels)-1L
  if (is.null(classes)) labels else labels[classes+1L]
}

# Retain a bounded set of ordinary k-means starts for the most recent graph
# in this R process. Each active fit keeps its own reference to the graph bank.
.recent_kmeans <- new.env(parent=emptyenv())

#' Find the cache of ordinary K-means starts for this adjacency
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param cache Per-fit environment in which to retain a reference to the shared start bank.
#' @return Environment holding the graph signature, starts and eviction order.
#' @noRd
.start_bank <- function(X,cache) {
  if (!is.null(cache$start_bank)) return(cache$start_bank)
  # A separate packed snapshot also detects edits made in place between fits.
  signature <- profile_signature_cpp(X)
  bank <- .recent_kmeans$bank
  if (is.null(bank) || !identical(bank$signature,signature)) {
    bank <- new.env(parent=emptyenv())
    bank$signature <- signature
    bank$order <- character()
    bank$starts <- new.env(parent=emptyenv())
    .recent_kmeans$bank <- bank
  }
  cache$start_bank <- bank
  bank
}

#' Reuse an ordinary K-means start only for the same graph and RNG state
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param G Number of fitted clusters.
#' @param nstart Number of K-means starts.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param both Whether to use incoming features as well as outgoing features.
#' @param cache Environment shared by initializations on this graph.
#' @return Zero-based allocation in node order.
#' @noRd
.seeded_kmeans <- function(X,G,nstart,seed,both,cache) {
  bank <- .start_bank(X,cache)
  key <- paste(G,nstart,seed,both,sep="/")
  entry <- bank$starts[[key]]
  # The seed argument locates a candidate. Compare the full input RNG state,
  # including the RNG kinds, before accepting it.
  state <- c(.GlobalEnv$.Random.seed)
  if (!is.null(entry) && identical(entry$state,state)) return(entry$labels)
  profiles <- .kmeans_profiles(X,both,cache)
  warned <- FALSE
  labels <- withCallingHandlers(unname(kmeans(profiles,G,nstart=nstart)$cluster)-1L,
                                warning=function(w) warned <<- TRUE)
  if (!warned) {
    if (is.null(entry)) {
      if (length(bank$order)==256L) {
        rm(list=bank$order[1L],envir=bank$starts)
        bank$order <- bank$order[-1L]
      }
      bank$order <- c(bank$order,key)
    }
    bank$starts[[key]] <- list(state=state,labels=labels)
  }
  labels
}

#' Choose the initial partition for one chain
#'
#' @param X Adjacency matrix in fitted vertex order.
#' @param G Number of fitted clusters.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param nstart Number of K-means starts.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param both Whether to use incoming features as well as outgoing features.
#' @param cache Environment shared by initializations on this graph.
#' @param reset_seed Whether the caller will restart the seeded RNG before the Gibbs sweeps.
#' @return Starting allocation in fitted vertex order, with labels from zero to G minus one.
#' @noRd
.initial <- function(X,G,init,nstart,seed=NULL,both=FALSE,cache=NULL,reset_seed=FALSE) {
  if (is.list(init)) return(as.vector(init[[1L]]))
  n <- nrow(X)
  if (init=="RANDOM") return(sample.int(G,n,replace=TRUE)-1L)
  if (G==1L) return(integer(n))
  if (G>=n) return(seq_len(n)-1L)
  if (!is.null(cache)) {
    distinct <- .profile_count(X,both,cache)
    if (init=="HCLUST" || G>distinct) {
      if (!is.null(cache$classes) && G>=distinct) return(.zero_distance_cut(cache,G))
      if (n>65536L) stop("Ward initialization exceeds the hclust limit of 65536 vertices")
      return(unname(cutree(.ward_tree(X,both,cache),G))-1L)
    }
    if (!is.null(cache$classes) && G==distinct && (init=="KMEANS" || n<=1000L))
      return(.exact_profile_start(cache$classes,G,nstart))
    standard_kmeans <- init=="KMEANS" || (init=="AUTO" && n<=1000L)
    if (standard_kmeans && n>=64L &&
        (inherits(X,"dgCMatrix") || typeof(X) %in% c("double","integer","logical"))) {
      if (reset_seed && init=="AUTO" && n>=128L && n<=1000L &&
          length(seed)==1L && is.numeric(seed) && !any(RNGkind() %in% c("user-supplied","Box-Muller")))
        return(.seeded_kmeans(X,G,nstart,seed,both,cache))
      profiles <- .kmeans_profiles(X,both,cache)
      return(unname(kmeans(profiles,G,nstart=nstart)$cluster)-1L)
    }
  }
  if (init=="AUTO" && n>1000L && inherits(X,"dgCMatrix")) {
    profiles <- Matrix::t(X)
    if (both) profiles <- rbind(profiles,X)
    if (!is.null(seed)) set.seed(seed)
    return(sparse_minibatch_cpp(profiles,G,nstart,1000L,1000L))
  }
  X <- .full_profiles(X,both,if (init=="AUTO" && n>1000L) cache)
  if (init %in% c("AUTO","KMEANS")) {
    # Usually the first G profiles already suffice. Avoid copying all rows of
    # a large adjacency profile matrix just to establish that they are distinct.
    enough <- !is.null(cache) || !anyDuplicated(X[seq_len(G),,drop=FALSE],MARGIN=1L) || nrow(unique(X))>=G
    if (enough) {
      if (init=="KMEANS" || n<=1000L)
        return(unname(kmeans(X,G,nstart=nstart)$cluster)-1L)
      return(.mini_batch_start(X,G,nstart,seed,cache$classes,reset_seed))
    }
  }
  unname(cutree(hclust(dist(X),method="ward.D2"),G))-1L
}

#' Initialize and run a single Gibbs chain
#'
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param G Number of fitted clusters.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param iterations Number of sweeps to retain after burn-in, per chain.
#' @param nb_rep_init Number of K-means starts per chain.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param burnin Number of initial sweeps to discard.
#' @param progress Optional callback for completed sweeps.
#' @param sampler Gibbs kernel, either collapsed or uncollapsed.
#' @param keep_parameters Whether to retain proportions and block probabilities for
#'   uncollapsed draws.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param capture_allocation_rng Whether to record the RNG state before the final parameter
#'   draw.
#' @return Raw sampler list containing allocations, collapsed scores, occupancy and optional
#'   parameter draws.
#' @noRd
.sample_allocations <- function(net,G,init,iterations,nb_rep_init,a0,alpha,burnin,progress=NULL,
                                sampler="uncollapsed",keep_parameters=TRUE,seed=NULL,capture_allocation_rng=FALSE) {
  X <- net$A
  automatic <- identical(init,"AUTO")
  z <- .initial(X,G,init,nb_rep_init,seed,both=automatic || net$directed,cache=net$initial_cache,
                reset_seed=automatic && !is.null(seed))
  stopifnot(length(z)==nrow(X), all(z==floor(z)), all(z>=0 & z<G))
  # The reference driver restarts the chain's RNG after obtaining its partition.
  if (automatic && !is.null(seed)) set.seed(seed)
  gibbs_cpp(.prepared_network(net),G,iterations,z,alpha,a0,net$directed,burnin,progress,
            sampler=="collapsed",keep_parameters,capture_allocation_rng)
}

#' Keep the chain that reaches the largest collapsed log joint score
#'
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param G Number of fitted clusters.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param iterations Number of sweeps to retain after burn-in, per chain.
#' @param nb_rep_init Number of K-means starts per chain.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param burnin Number of initial sweeps to discard.
#' @param seeds Seeds in chain order.
#' @param sampler Gibbs kernel, either collapsed or uncollapsed.
#' @param progress Optional callback receiving the one-based chain index and completed
#'   sweeps.
#' @param keep_parameters Whether to retain proportions and block probabilities for
#'   uncollapsed draws.
#' @param capture_allocation_rng Whether to record the RNG state before the final parameter
#'   draw.
#' @return Winning raw fit, with chain modes and the one-based winning index for multiple
#'   chains.
#' @noRd
.sample_chains <- function(net, G, init, iterations, nb_rep_init, a0, alpha, burnin,
                           seeds, sampler, progress=NULL, keep_parameters=TRUE,capture_allocation_rng=FALSE) {
  if (length(seeds) > 1L && is.character(init) && identical(toupper(init), "HCLUST")) {
    X <- net$A
    init <- list(.initial(X,G,init,nb_rep_init,both=net$directed,cache=net$initial_cache))
  }
  peaks <- numeric(length(seeds))
  winner <- 1L
  allocation_rng <- NULL
  for (i in seq_along(seeds)) {
    set.seed(seeds[[i]])
    tick <- NULL
    if (!is.null(progress)) {
      progress(i, 0)
      # Associate sweep updates with the current chain.
      tick <- function(sweeps) progress(i, sweeps)
    }
    candidate <- .sample_allocations(net, G, init, iterations, nb_rep_init, a0, alpha,
                                     burnin, tick, sampler, keep_parameters, seeds[[i]],
                                     capture_allocation_rng && i==length(seeds))
    if (!is.null(candidate$allocation_rng)) {
      allocation_rng <- candidate$allocation_rng
      candidate$allocation_rng <- NULL
    }
    peaks[i] <- max(candidate$lps)
    if (i == 1L || peaks[i] > peaks[winner]) {
      winner <- i
      best <- candidate
    }
    rm(candidate)
  }
  if (length(seeds) > 1L) {
    best$selected_chain <- winner
    best$chain_modes <- data.frame(chain=seq_along(seeds), seed=unlist(seeds), max_lps=peaks)
  }
  if (!is.null(allocation_rng)) best$allocation_rng <- allocation_rng
  best
}

#' Find the retained draws with the most occupied clusters
#'
#' @param samples List of retained zero-based allocations in sweep order.
#' @return One-based draw indices in chronological order.
#' @noRd
.max_occupancy_draws <- function(samples) {
  occupied <- vapply(samples, function(z) length(unique(as.integer(z))), integer(1))
  which(occupied == max(occupied))
}

#' Find the highest-scoring draw among the eligible allocations
#'
#' @param fit Fit containing the retained draws or model summary needed here.
#' @param eligible One-based indices of the draws included in the summary.
#' @return The stored allocation row for the earliest maximizing draw.
#' @noRd
.restricted_map <- function(fit, eligible=.max_occupancy_draws(fit$clusterList)) {
  fit$clusterList[[eligible[which.max(fit$lps[eligible])]]]
}

#' Sample allocations in a Bernoulli stochastic block model
#'
#' Updates each vertex label conditional on the other labels.
#' The collapsed sampler temporarily removes the vertex and evaluates the
#' Dirichlet allocation weight and beta-integrated predictive probability of
#' its incident edges and nonedges. The uncollapsed sampler updates labels
#' conditional on sampled proportions and block probabilities.
#' If extreme prior shapes produce unrepresentable allocation weights, sampling
#' stops with a numerical error.
#' Directed graphs have an independent probability for each ordered block pair.
#' Undirected graphs share one probability per unordered block pair.
#'
#' @param Y A nonempty simple igraph graph. The sampler reads its direction
#'   and uses binary edge presence, ignoring weight attributes. A square binary
#'   adjacency matrix with zero diagonal is also accepted, including sparse
#'   matrices from the \pkg{Matrix} package. An asymmetric matrix
#'   selects a directed SBM (rows send, columns receive). A symmetric matrix
#'   selects an undirected SBM. For a directed network whose ties are all
#'   reciprocal, pass an igraph object built with \code{mode = "directed"}.
#' @param G One or more positive integer cluster counts. Each chain uses one
#'   fixed count. The default fits every count from 2 through 20.
#' @param init The default \code{"AUTO"} uses ordinary K-means through 1,000
#'   nodes and mini-batch K-means above 1,000 nodes, using combined outgoing
#'   and incoming adjacency profiles. Large dense graphs use
#'   \code{ClusterR::MiniBatchKmeans}. Large sparse graphs use a native
#'   implementation with k-means++ seeding. Each seed contributes one initial
#'   observation to its center. Each pass shuffles the nodes and updates the
#'   running center means in batches of up to 1,000 nodes. A start ends when
#'   consecutive passes give the same assignments or after 1,000 batches.
#'   The initializer retains the partition with the smallest observed full-data
#'   sum of squared distances to the centers. The sparse and dense methods can
#'   yield different starting partitions for the same seed.
#'   Each automatic start uses its chain seed, which is reset before Gibbs sampling.
#'   For graphs of 128 to 1,000 nodes, repeated fits in the same R process can
#'   reuse up to 256 warning-free automatic K-means starts for the most recent
#'   graph. Reuse requires the same adjacency in vertex order, cluster count,
#'   number of starts and initialization RNG state. Each fit runs new Gibbs sweeps.
#'   Explicit \code{"KMEANS"} uses ordinary K-means at every size.
#'   Other choices are \code{"HCLUST"} (Ward clustering), \code{"RANDOM"}, and
#'   a list containing a zero-based initial label vector in fitted vertex order.
#'   The sparse mini-batch initializer keeps node profiles sparse and stores
#'   one dense center per cluster. Ordinary K-means may construct dense profiles.
#'   Random and supplied starts skip profile construction.
#'   When there are fewer distinct profiles than requested clusters, K-means
#'   initialization falls back to Ward. For one cluster or at least as many
#'   requested clusters as nodes, the automatic start uses the trivial partition.
#' @param iterations Number of Gibbs sweeps to retain after burn-in, per chain.
#'   If this is smaller than the number of nodes, the function warns once before
#'   sampling and continues with the requested number of draws.
#' @param relabel Align retained draws by fixed-pivot ECR by default.
#'   Set to FALSE to return the original sampled labels.
#'   The pivot is the allocation selected by \code{membership_method}.
#'   All cluster labels are exchangeable under the symmetric prior. Among
#'   permutations with equal agreement, ECR prefers the one fixing more labels.
#' @param burnin Number of initial sweeps to discard before returning or aligning
#'   draws. Each chain runs \code{burnin + iterations} sweeps.
#' @param estimate_evidence Compute the log marginal likelihood by default.
#'   Set to FALSE to skip evidence estimation and auxiliary chains.
#' @param cores Maximum number of local R worker processes for sampling independent
#'   chains or cluster counts. The default of one runs in the current process.
#'   Workers first cover different counts. Additional workers share the chains
#'   for a count. Each active worker needs memory for the network and its draws.
#'   User-supplied generators and Box-Muller normal draws use one process to
#'   preserve the generator's private state.
#' @param progress Show a console progress bar. Defaults to TRUE in interactive
#'   R sessions. Each requested model contributes two stages, Gibbs sampling and
#'   finalizing the fit (including evidence estimation when enabled). Serial
#'   sampling updates by sweep and parallel sampling updates as batches finish.
#'   The percentage measures progress through these stages.
#' @param seed Random seed for initialization and sampling, applied separately
#'   for each cluster count so its fit reproduces the corresponding scalar call.
#' @param chains Number of Gibbs chains per cluster count, default 1. With
#'   multiple chains, chain \eqn{j} uses integer seed \code{seed + (j - 1)}.
#'   Each chain receives the full burn-in and retained iteration counts.
#' @param nb_rep_init Number of starts for ordinary or mini-batch K-means (default 10).
#' @param n0 Positive common shape of the symmetric Dirichlet prior on cluster proportions.
#' @param a0 Positive shape for both parameters of the symmetric beta prior.
#' @param sampler The default, \code{"uncollapsed"}, samples and returns
#'   cluster proportions and block edge probabilities. Set \code{sampler = "collapsed"}
#'   to integrate out these parameters during each vertex update.
#'   The selected sampler also generates any auxiliary chains used for evidence.
#' @param membership_method How to choose the displayed partition from draws with
#'   maximum observed occupancy. The default \code{"map"} selects the largest
#'   collapsed log joint score. The alternatives \code{"vi"} and \code{"binder"}
#'   minimize the Jensen lower bound on posterior expected variation of information
#'   and expected equal-cost Binder loss, respectively. Both use the same eligible
#'   draws to estimate co-clustering probabilities and as candidate partitions
#'   (the sampled-draw search in \pkg{mcclust.ext}). The earliest minimizer is
#'   retained on ties. The calculation pools equivalent partitions with their
#'   frequencies and does not require a dense node-by-node similarity matrix.
#' @return A single cluster count returns a \code{BayesSBM_fit}. Multiple counts
#' return a \code{BayesSBM_fits} list in the requested order, named by cluster
#' count. For example, \code{fits[["6"]]} retrieves the six-cluster fit.
#' When multiple distinct counts are fitted and all marginal likelihood estimates are finite,
#' fitting prints the top three counts (or fewer if fewer were fitted) and their
#' posterior percentages under a uniform prior, even on assignment. See
#' \code{\link{probabilities}} for the full table.
#'
#' Each single fit contains the following components:
#' \describe{
#'   \item{\code{clusterList}, \code{lps}}{One single-row integer matrix per
#'   retained sweep, with labels from zero to \code{G - 1} in fitted vertex
#'   order. Each score is the natural log joint mass of the graph and its
#'   allocation given \code{G}, integrating out the model parameters.}
#'   \item{\code{membership}, \code{membership_method}}{Integer node membership
#'   vector and the method that selected it. The maximum observed occupancy can
#'   be smaller than \code{G}. Selection applies for either value of \code{relabel}.
#'   Evidence estimation uses all retained draws.}
#'   \item{\code{membership_matrix}, \code{membership_draws}}{When relabelling
#'   is enabled, the node-by-cluster matrix contains membership frequencies
#'   conditional on the maximum observed occupancy. The integer vector gives
#'   the one-based indices of the draws used in that average.}
#'   \item{\code{sampler}, \code{parameters}}{The sampler name and, for the
#'   uncollapsed sampler, parameter draws. \code{parameters$proportions} is a
#'   draw-by-cluster matrix. \code{parameters$edge_probabilities} is a
#'   source-cluster-by-target-cluster-by-draw array, symmetric within each draw
#'   for an undirected graph. Draw \eqn{s} is conditional on
#'   \code{clusterList[[s]]}. Stored label \eqn{g} indexes position \eqn{g+1}
#'   in R. ECR applies the same draw-specific permutation to the labels,
#'   proportions and both block axes, including unoccupied clusters.}
#'   \item{\code{graph}, \code{metagraph}}{The fitted graph in vertex order
#'   and its cluster-level summary. Use \code{plot(fit)} for the selected
#'   partition, \code{\link{plot_metagraph}(fit)} for the metagraph, and
#'   \code{\link{plot_connectivity_matrix}(fit)} for observed tie percentages
#'   and cluster sizes.}
#'   \item{\code{chain_modes}, \code{selected_chain}}{For multiple chains,
#'   a data frame of chain numbers, seeds and maximum retained \code{lps},
#'   and the one-based index of the first chain attaining the largest maximum.
#'   Selection uses every retained allocation before filtering by occupancy.
#'   The selected chain supplies all draws, summaries and evidence estimates.
#'   Auxiliary lower-count models use the same rule.}
#'   \item{\code{log_marginal_likelihood}, \code{evidence_comparison}}{When
#'   requested, an estimate of the log marginal likelihood. The comparison
#'   records variance diagnostics when choosing between estimators for empty
#'   clusters. See the Marginal likelihood section for the method.}
#' }
#' @section Metagraph:
#' The weighted igraph object \code{metagraph} summarizes that allocation. Its
#' vertices are the zero-based cluster IDs, with attributes \code{group_size}
#' (number of fitted vertices) and \code{proportion} (fraction of all vertices).
#' Edge \code{weight} is \code{edge_count / possible_pairs}. A loop summarizes
#' within-cluster ties between distinct vertices. Directed pairs retain their
#' orientation, and undirected ties are counted once. The graph attribute
#' \code{connection_probability} is the full cluster-by-cluster matrix, with rows
#' as sources and columns as destinations. Zero probabilities have no metagraph
#' edge. An empty cluster remains an isolated vertex with proportion zero.
#' The matrix assigns a singleton cluster a diagonal value of one by convention.
#' Cells involving an empty cluster have value \code{NA}. The metagraph's vertex \code{label} numbers clusters from 1 in
#' the plot. Each cluster is a circle filled with its color from \code{plot(fit)}.
#' Vertex sizes scale with the square root of the cluster proportion, subject
#' to a minimum for legibility. Edge widths scale with probability.
#' See Metodiev et al. (2026), Appendix C.2,
#' \url{https://arxiv.org/pdf/2607.23998#page=37}.
#' @section Marginal likelihood:
#' With \code{estimate_evidence = TRUE}, \code{fit$log_marginal_likelihood} is a
#' single estimate of \eqn{\log p(Y\mid G)}. An estimation failure produces
#' a warning and \code{NA_real_}, preserving the sampled allocations.
#' For one cluster the value is exact. For fully occupied draws the estimator uses
#' split-sample THAMES. The general THAMES
#' routine is \code{thamesblock::thamesblock}. Both
#' estimators return log reciprocal evidence, which is negated here.
#' For two fully occupied clusters with exchangeable labels, BayesSBM computes the
#' same split-sample THAMES estimate by reusing the truncation set and uniform
#' sample across all eleven thresholds. Ties in ECR label matching use the
#' same \code{label.switching::ecr} convention as the general THAMES routine.
#' If any retained draw has an empty cluster, \code{fit$evidence_comparison}
#' reports \code{method}, \code{p0}, \code{p0_log_variance} and
#' \code{thames_log_variance}. The sampler selects Nobile only if the estimated
#' variance of the log empty-label probability is strictly smaller than the
#' estimated variance of the direct log THAMES evidence. Ties select THAMES.
#' For each series of contributions, the comparison uses the sample variance
#' divided by the sample size, squared sample mean and squared
#' \eqn{1-\hat\phi}, with a first-order autoregressive fit as in Supplement B.1
#' of Metodiev et al. (2026). The empty-label series uses each retained draw's
#' fraction of empty exchangeable labels. THAMES uses reciprocal weights from
#' the held-out half, including zeros. These are conditional Monte Carlo
#' variances. They exclude uncertainty in the lower-model evidence and the
#' estimated truncation volume. A split with too few draws or no supported
#' held-out draws gives THAMES infinite estimated variance.
#'
#' For empty draws beyond the exchangeable binary case, BayesSBM builds a
#' product truncation set from the ECR-aligned training half. All
#' labels without a fixed node share the same allowed
#' nodes. This allows exact counting of the distinct permuted boxes even when
#' labels are absent. The eleven training-score cutoffs share one uniform sample.
#'
#' When Nobile is selected the sampler calls \code{thamesblock::compute_nobile_identity}
#' for the adjacent-model identity
#' \eqn{\log Z_G = \log Z_{G-1} + \log P(N_h=0) - \log P(N_h=0\mid Y)}.
#' The posterior probability of emptiness uses all retained draws before ECR
#' relabelling or selection by occupancy. Auxiliary chains use the same graph, edge
#' priors, sweep count, burn-in and common Dirichlet shape. The empty-label
#' probability is estimated by averaging over all labels. Within a call, compatible models share their lower-model evidence estimate.
#' Auxiliary chains start from the supplied seed so separate and joint fits use the
#' same baseline. Auxiliary chains use automatic initialization when a custom initial
#' allocation was supplied. Rare empty events increase Monte Carlo uncertainty.
#' @examples
#' g <- igraph::make_ring(6, directed = TRUE)
#' fit <- ClustSBM(g, G = 2, iterations = 20, burnin = 0, seed = 7)
#' head(fit$lps)
#' fit$log_marginal_likelihood
#' fits <- ClustSBM(g, G = c(2, 3), iterations = 20, burnin = 0)
#' fits[["3"]]$membership
#' @useDynLib BayesSBM, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats cutree dist hclust kmeans
#' @export
ClustSBM <- function(Y,G=2:20,init="AUTO",iterations=1000,seed=2025,nb_rep_init=10,
                          n0=1,a0=1,
                          relabel=TRUE,burnin=2000L,estimate_evidence=TRUE,cores=1L,
                          progress=interactive(),sampler=c("uncollapsed","collapsed"),chains=1L,
                          membership_method=c("map","vi","binder")) {
  sampler <- match.arg(sampler)
  membership_method <- match.arg(membership_method)
  if (!is.list(init)) init <- match.arg(toupper(init),c("AUTO","HCLUST","KMEANS","RANDOM"))
  # R would otherwise partially match the old names to a0 and burnin.
  supplied <- match.call(function(...) NULL, expand.dots=FALSE)$...
  if (any(c("a","b") %in% names(supplied))) stop("Use a0 for the symmetric Beta(a0, a0) edge prior")
  stopifnot(.shape(n0), .shape(a0))
  net <- .network(Y,prepare=TRUE)
  on.exit(if (!is.null(net$initial_cache$prepared)) release_network_cpp(net$initial_cache$prepared),add=TRUE)
  stopifnot(is.logical(estimate_evidence),length(estimate_evidence)==1L,!is.na(estimate_evidence))
  if (!is.numeric(G) || !is.null(dim(G)) || !length(G) ||
      !all(is.finite(G) & G>=1 & G<=.Machine$integer.max & G==floor(G)))
    stop("G must be a nonempty vector of positive integers")
  G <- as.integer(G)
  stopifnot(.count(iterations), .count(nb_rep_init), .count(cores), .count(chains))
  seeds <- list(seed)
  if (chains > 1L) {
    if (length(seed)!=1L || !is.numeric(seed) || !is.finite(seed) || seed!=trunc(seed) ||
        seed < -.Machine$integer.max || as.double(seed) + (chains-1) > .Machine$integer.max)
      stop("For multiple chains, seed through seed + chains - 1 must be valid integer seeds.")
    seeds <- seq.int(as.integer(seed), length.out=chains)
  }
  stopifnot(is.logical(progress), length(progress)==1L, !is.na(progress))
  stopifnot(is.logical(relabel), length(relabel)==1L, !is.na(relabel),
            is.numeric(burnin), length(burnin)==1L, is.finite(burnin),
            burnin==floor(burnin), burnin>=0,
            as.double(iterations)+burnin <= .Machine$integer.max)
  priors <- lapply(G,function(k) rep(n0,k))

  nodes <- nrow(net$A)
  # Within this fit each graph-based initializer uses the same profile columns.
  # The tree and the distinct-profile count depend only on the graph.
  if (is.null(net$initial_cache)) net$initial_cache <- new.env(parent=emptyenv())
  net$initial_cache$reuse_profiles <- length(G)>1L || chains>1L
  net$initial_cache$limit <- min(nodes-1L,max(G))
  if (iterations < nodes) {
    warning(sprintf(paste0("Requested %d retained posterior draw%s per chain for a graph with %d nodes. ",
                           "Set iterations = %d or higher in ClustSBM() to increase the posterior sample size."),
                    iterations, if (iterations == 1L) "" else "s", nodes, nodes),
            call.=FALSE, immediate.=TRUE)
  }

  graph <- Y
  if (!igraph::is_igraph(graph)) {
    if (inherits(net$A,"dgCMatrix")) {
      graph <- igraph::make_graph(network_endpoints_cpp(.prepared_network(net)),n=nodes,directed=net$directed)
    } else {
      mode <- if (net$directed) "directed" else "undirected"
      graph <- igraph::graph_from_adjacency_matrix(net$A,mode=mode,diag=FALSE)
    }
    labels <- rownames(net$A)
    if (is.null(labels)) labels <- colnames(net$A)
    if (!is.null(labels)) graph <- igraph::set_vertex_attr(graph,"name",value=labels)
  }

  # A lower model may itself be a requested fit. Its slot can hold the raw
  # draws until it is summarized, in the order the caller requested.
  evidence_cache <- new.env(parent=emptyenv())
  lower_init <- if (is.list(init)) "AUTO" else init
  kind <- RNGkind()
  portable_rng <- !("user-supplied" %in% kind) && kind[2L]!="Box-Muller"
  serial <- (length(G)==1L && chains==1L) || cores==1L || !portable_rng
  reuse <- estimate_evidence && is.unsorted(G) && !is.list(init) && !is.null(seed) && portable_rng
  fits <- vector("list",length(G))
  # Supply draws at one fewer cluster when the adjacent-model identity needs them.
  sample_lower <- function(alpha) {
    k <- length(alpha)
    # Reuse the lower-model settings for evidence-only and full parameter draws.
    run_chains <- function(keep=FALSE,capture=FALSE)
      .sample_chains(net,k,lower_init,iterations,nb_rep_init,a0,alpha,burnin,seeds,sampler,
                     keep_parameters=keep,capture_allocation_rng=capture)
    if (reuse) {
      future <- which(G==k & seq_along(G)>i)
      for (j in future) {
        if (!identical(priors[[j]],alpha)) next
        prepared <- fits[[j]]
        if (is.null(prepared)) {
          if (sampler=="collapsed") {
            warned <- FALSE
            prepared <- withCallingHandlers(run_chains(),warning=function(w) warned <<- TRUE)
            if (warned) return(prepared)
          } else {
            # A full uncollapsed fit also stores parameter draws. On a
            # warning or error, use the ordinary lower fit and leave the
            # full fit for its original turn.
            before <- .GlobalEnv$.Random.seed
            prepared <- tryCatch(run_chains(keep=TRUE,capture=TRUE),warning=function(w) NULL,error=function(e) NULL)
            if (is.null(prepared)) {
              assign(".Random.seed",before,envir=.GlobalEnv)
              break
            }
          }
          prepared$rng_state <- .GlobalEnv$.Random.seed
          fits[[j]] <<- prepared
        }
        if (isTRUE(prepared$sampling_warning)) break
        endpoint <- if (sampler=="collapsed") prepared$rng_state else prepared$allocation_rng
        assign(".Random.seed",endpoint,envir=.GlobalEnv)
        return(prepared)
      }
    }
    run_chains()
  }
  # Each requested model has a sampling stage and a finalization stage.
  completed <- 0
  show <- if (progress) .fit_progress(2 * length(G))
  if (progress) on.exit(if (completed < 2 * length(G)) cat("\n", file=stderr()), add=TRUE)
  # Finalize the winning chain for one cluster count, then build its allocation summaries.
  fit_one <- function(k,alpha,fit=NULL) {
    if (is.null(fit)) {
      tick <- NULL
      if (progress) tick <- function(chain,sweeps) {
        stage <- sprintf("G = %d | Gibbs sampling",k)
        if (chains > 1L) stage <- sprintf("%s | chain %d/%d",stage,chain,chains)
        show(completed+(chain-1+sweeps/(burnin+iterations))/chains,stage)
      }
      fit <- .sample_chains(net,k,init,iterations,nb_rep_init,a0,alpha,burnin,seeds,sampler,tick)
    } else {
      assign(".Random.seed",fit$rng_state,envir=.GlobalEnv)
      fit$rng_state <- NULL
      fit$allocation_rng <- NULL
      fit$sampling_warning <- NULL
      if (serial && progress) show(completed+1,sprintf("G = %d | Using previously sampled chains",k))
    }
    if (serial) completed <<- completed+1
    fit$sampler <- sampler
    fit$graph <- graph
    if (estimate_evidence) {
      if (progress) show(completed,sprintf("G = %d | Estimating marginal likelihood",k))
      fit$log_marginal_likelihood <- tryCatch(
        .log_evidence(fit,net,alpha,a0,seed,sample_lower,evidence_cache,is.list(init)),
        error=function(e) {
          warning("Log marginal likelihood unavailable: ",conditionMessage(e),call.=FALSE)
          NA_real_
        })
      fit$evidence_comparison <- evidence_cache$comparisons[[.evidence_key(alpha,is.list(init))]]
    }
    fit$worker_log_evidence <- NULL
    if (progress) show(completed,sprintf("G = %d | Summarizing fit",k))
    eligible <- which(fit$occupied == max(fit$occupied))
    fit$occupied <- NULL
    fit$empty <- NULL
    fit$membership_method <- membership_method
    pivot <- if (membership_method=="map") .restricted_map(fit,eligible) else {
      index <- consensus_draw_cpp(fit$clusterList,eligible,k,membership_method=="vi")
      fit$clusterList[[index]]
    }
    fit$membership <- as.integer(pivot)
    fit$metagraph <- .metagraph(net,k,fit$membership)
    if (relabel) {
      fit$clusterList <- .align_ecr(fit$clusterList,pivot,alpha,!is.null(fit$parameters))
      permutation <- attr(fit$clusterList,"permutation",exact=TRUE)
      if (!is.null(permutation)) {
        fit$parameters <- align_parameters_cpp(fit$parameters,permutation)
        attr(fit$clusterList,"permutation") <- NULL
      }
      fit$membership_draws <- eligible
      fit$membership_matrix <- membership_frequencies_cpp(fit$clusterList,eligible,k)
      dimnames(fit$membership_matrix) <- list(rownames(net$A),as.character(seq_len(k)-1L))
    }
    completed <<- completed+1
    if (progress && completed==2*length(G)) show(completed,"Done")
    structure(fit,class="BayesSBM_fit")
  }
  if (!serial) {
    sampled <- NULL
    if (progress) {
      # Convert the pooled number of completed chains to sampling-stage progress.
      sampled <- function(n) show(n/chains,sprintf("Parallel sampling | %d/%d chains sampled",n,as.double(length(G))*chains))
      sampled(0L)
    }
    fits <- .parallel_allocations(cores,G,priors,net,init,iterations,nb_rep_init,a0,burnin,seeds,sampler,sampled,reuse,estimate_evidence)
    completed <- length(G)
  }
  for (i in seq_along(G)) {
    finalized <- fit_one(G[i],priors[[i]],fits[[i]])
    fits[[i]] <- finalized
  }
  if (progress) cat("\n", file=stderr())
  if (length(G)==1L) return(fits[[1L]])
  names(fits) <- as.character(G)
  if (estimate_evidence) {
    if (anyDuplicated(G)) {
      cat("Posterior probabilities unavailable: repeated cluster counts.\n")
    } else if (any(!is.finite(.fit_log_evidence(fits)))) {
      cat("Posterior probabilities unavailable: incomplete marginal likelihood estimates.\n")
    } else {
      probabilities(fits)
    }
  }
  structure(fits, class = c("BayesSBM_fits", "list"))
}
