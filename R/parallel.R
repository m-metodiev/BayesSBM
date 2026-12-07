#' Sample a worker model and mark warnings relevant to reuse
#'
#' Worker warnings are local. Record whether borrowing these draws would
#' suppress a warning that a lower-model call would have issued on the master.
#'
#' @param ... Further arguments passed to the underlying sampler.
#' @param reuse Whether lower models may reuse worker draws and RNG checkpoints.
#' @param last_chain Whether this worker owns the final chain in serial order.
#' @return Raw winning-chain fit, optionally including an allocation RNG checkpoint.
#' @noRd
.sample_worker_model <- function(...,reuse=FALSE,last_chain=TRUE) {
  if (!reuse) return(.sample_chains(...))
  warned <- FALSE
  fit <- withCallingHandlers(.sample_chains(...,capture_allocation_rng=last_chain),
                             warning=function(w) warned <<- TRUE)
  if (warned) fit$sampling_warning <- TRUE
  fit
}

#' Try computing evidence on the worker holding the winning draws
#'
#' Fully occupied models use only their own winning chain. An empty label
#' requires the lower-model recursion and its ordered cache on the main process.
#'
#' @param fit Fit containing the retained draws or model summary needed here.
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @return Finite-model log evidence on success, or NULL to defer evaluation to the main
#'   process.
#' @noRd
.worker_evidence <- function(fit,net,alpha,a0,seed) {
  if (length(alpha)<3L || length(fit$lps)<4L || any(fit$empty>0L) || is.null(seed))
    return(NULL)
  endpoint <- .GlobalEnv$.Random.seed
  value <- tryCatch(.model_evidence(fit,net,alpha,a0,seed)$logZ,
                    warning=function(w) NULL,message=function(m) NULL,error=function(e) NULL)
  # Recompute on the caller for diagnostics or an estimator that uses the
  # global RNG. A successful portable precomputation must be side-effect free.
  if (!identical(endpoint,.GlobalEnv$.Random.seed)) {
    assign(".Random.seed",endpoint,envir=.GlobalEnv)
    return(NULL)
  }
  value
}

#' Compress repeated allocation rows for socket transfer
#'
#' Only the worker-to-master transfer uses this index. Reconstruct the full
#' ordered list before computing evidence or finalizing a fit on the master.
#'
#' @param fit Fit containing the retained draws or model summary needed here.
#' @return Fit with compressed clusterList and optional row index.
#' @noRd
.pack_worker_fit <- function(fit) {
  index <- shared_draw_index_cpp(fit$clusterList)
  if (!is.null(index)) {
    fit$clusterList <- fit$clusterList[!duplicated(index)]
    fit$worker_draw_index <- index
  }
  labels <- pack_worker_labels_cpp(fit$clusterList,length(fit$empty))
  if (!is.null(labels)) fit$clusterList <- labels
  fit
}

#' Restore worker allocations in their original sweep order
#'
#' @param fit Fit containing the retained draws or model summary needed here.
#' @return Fit with its complete clusterList restored.
#' @noRd
.unpack_worker_fit <- function(fit) {
  if (is.raw(fit$clusterList)) fit$clusterList <- unpack_worker_labels_cpp(fit$clusterList)
  index <- fit$worker_draw_index
  if (!is.null(index)) {
    fit$clusterList <- fit$clusterList[index]
    fit$worker_draw_index <- NULL
  }
  fit
}

#' Fit a batch of cluster counts on one socket worker
#'
#' Every chain starts at its specified seed, independently of the worker
#' assignment. Send the adjacency matrix once per worker.
#'
#' @param indices One-based indices of requested models assigned to this worker.
#' @param G Vector of requested cluster counts, in caller order.
#' @param priors List of Dirichlet shape vectors in requested model order.
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param iterations Number of sweeps to retain after burn-in, per chain.
#' @param nb_rep_init Number of K-means starts per chain.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param burnin Number of initial sweeps to discard.
#' @param seeds Seeds in chain order.
#' @param kind RNG kinds to restore on this worker.
#' @param sampler Gibbs kernel, either collapsed or uncollapsed.
#' @param reuse Whether lower models may reuse worker draws and RNG checkpoints.
#' @param evidence Whether to attempt worker-side evidence estimation for the assigned
#'   models.
#' @return List of packed winning fits with the serial-equivalent RNG endpoints.
#' @noRd
.sample_batch <- function(indices,G,priors,net,init,iterations,nb_rep_init,a0,burnin,seeds,kind,sampler,reuse,evidence) {
  if (is.null(net)) net <- .GlobalEnv[["net"]]
  do.call(RNGkind,as.list(kind))
  lapply(indices,function(i) {
    fit <- .sample_worker_model(net,G[i],init,iterations,nb_rep_init,a0,priors[[i]],burnin,seeds,sampler,
                                reuse=reuse)
    fit$rng_state <- .GlobalEnv$.Random.seed
    if (evidence[i]) {
      seed <- seeds[[if (length(seeds)==1L) 1L else fit$selected_chain]]
      fit$worker_log_evidence <- .worker_evidence(fit,net,priors[[i]],a0,seed)
    }
    .pack_worker_fit(fit)
  })
}

#' Run the assigned chains and retain the local winner on the worker
#'
#' Each worker stays with one model and retains only its highest-scoring chain.
#' Return scores first so only the global winner's draws cross the socket.
#'
#' @param indices One-based chain indices for this model.
#' @param model One-based index of the model assigned to this worker.
#' @param G Vector of requested cluster counts, in caller order.
#' @param priors List of Dirichlet shape vectors in requested model order.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param iterations Number of sweeps to retain after burn-in, per chain.
#' @param nb_rep_init Number of K-means starts per chain.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param burnin Number of initial sweeps to discard.
#' @param seeds Seeds in chain order.
#' @param kind RNG kinds to restore on this worker.
#' @param sampler Gibbs kernel, either collapsed or uncollapsed.
#' @param reuse Whether lower models may reuse worker draws and RNG checkpoints.
#' @return Chain peaks, warning status and any required RNG checkpoints.
#' @noRd
.worker_chains <- function(indices,model,G,priors,init,iterations,nb_rep_init,a0,burnin,seeds,kind,sampler,reuse) {
  do.call(RNGkind,as.list(kind))
  state <- .GlobalEnv[[".BayesSBM_worker"]]
  last <- any(indices==length(seeds))
  fit <- .sample_worker_model(state$net,G[model],init,iterations,nb_rep_init,a0,priors[[model]],
                              burnin,seeds[indices],sampler,reuse=reuse,last_chain=last)
  peaks <- if (length(indices)==1L) max(fit$lps) else fit$chain_modes$max_lps
  peak <- max(peaks)
  if (is.null(state$peak) || peak>state$peak) {
    state$peak <- peak
    state$fit <- fit
  }
  # The serial fit leaves R at the last chain, including when another chain wins.
  list(peaks=peaks,rng=if (last) .GlobalEnv$.Random.seed,
       allocation_rng=fit$allocation_rng,warned=isTRUE(fit$sampling_warning))
}

#' Retrieve a winning chain from its owning worker
#'
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param seed Integer RNG seed, or NULL to use the current stream.
#' @param evidence Whether to attempt worker-side evidence estimation for the assigned
#'   models.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @return Packed fit with optional worker-computed evidence.
#' @noRd
.winner_fit <- function(alpha,seed,evidence,a0) {
  state <- .GlobalEnv[[".BayesSBM_worker"]]
  fit <- state$fit
  if (evidence) fit$worker_log_evidence <- .worker_evidence(fit,state$net,alpha,a0,seed)
  .pack_worker_fit(fit)
}

#' Distribute chains of one model across several workers
#'
#' @param cl Local socket cluster.
#' @param G Vector of requested cluster counts, in caller order.
#' @param priors List of Dirichlet shape vectors in requested model order.
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param iterations Number of sweeps to retain after burn-in, per chain.
#' @param nb_rep_init Number of K-means starts per chain.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param burnin Number of initial sweeps to discard.
#' @param seeds Seeds in chain order.
#' @param sampler Gibbs kernel, either collapsed or uncollapsed.
#' @param sampled Optional callback receiving the cumulative number of completed chains.
#' @param reuse Whether lower models may reuse worker draws and RNG checkpoints.
#' @param evidence Whether to attempt worker-side evidence estimation for the assigned
#'   models.
#' @return List of winning fits with global chain indices and RNG endpoints in model order.
#' @noRd
.split_chains <- function(cl,G,priors,net,init,iterations,nb_rep_init,a0,burnin,seeds,sampler,sampled,reuse,evidence) {
  chains <- length(seeds)
  shares <- rep.int(1L,length(G))
  while (sum(shares)<length(cl)) {
    cost <- as.double(G)^2/shares
    cost[shares==chains] <- 0
    i <- which.max(cost)
    shares[i] <- shares[i]+1L
  }
  model <- rep(seq_along(G),shares)
  jobs <- unlist(lapply(shares,function(n) parallel::splitIndices(chains,n)),recursive=FALSE)
  owner <- lapply(G,function(k) integer(chains))
  peaks <- lapply(G,function(k) numeric(chains))
  rng <- vector("list",length(G))
  allocation_rng <- vector("list",length(G))
  warned <- logical(length(G))
  .BayesSBM_worker <- new.env(parent=emptyenv())
  .BayesSBM_worker$net <- net
  parallel::clusterExport(cl,".BayesSBM_worker",envir=environment())
  args <- list(G=G,priors=priors,init=init,iterations=iterations,nb_rep_init=nb_rep_init,
               a0=a0,burnin=burnin,seeds=seeds,kind=RNGkind(),sampler=sampler,reuse=reuse)
  rounds <- if (is.null(sampled)) 1L else max(lengths(jobs))
  done <- 0
  for (r in seq_len(rounds)) {
    active <- which(lengths(jobs)>=r)
    indices <- if (is.null(sampled)) jobs[active] else lapply(jobs[active],`[`,r)
    results <- parallel::clusterMap(cl[active],.worker_chains,indices,model[active],
                                    MoreArgs=args,SIMPLIFY=FALSE,USE.NAMES=FALSE)
    for (j in seq_along(results)) {
      worker <- active[j]
      i <- model[worker]
      peaks[[i]][indices[[j]]] <- results[[j]]$peaks
      owner[[i]][indices[[j]]] <- worker
      if (!is.null(results[[j]]$rng)) rng[[i]] <- results[[j]]$rng
      if (!is.null(results[[j]]$allocation_rng)) allocation_rng[[i]] <- results[[j]]$allocation_rng
      warned[i] <- warned[i] || results[[j]]$warned
    }
    done <- done+sum(lengths(indices))
    if (!is.null(sampled)) sampled(done)
  }
  winners <- vapply(peaks,which.max,integer(1))
  workers <- vapply(seq_along(G),function(i) owner[[i]][winners[i]],integer(1))
  fits <- parallel::clusterMap(cl[workers],.winner_fit,priors,seeds[winners],evidence,
                               MoreArgs=list(a0=a0),SIMPLIFY=FALSE,USE.NAMES=FALSE)
  for (i in seq_along(fits)) {
    fits[[i]] <- .unpack_worker_fit(fits[[i]])
    fits[[i]]$selected_chain <- winners[i]
    fits[[i]]$chain_modes <- data.frame(chain=seq_along(seeds),seed=unlist(seeds),max_lps=peaks[[i]])
    fits[[i]]$rng_state <- rng[[i]]
    fits[[i]]$allocation_rng <- allocation_rng[[i]]
    if (warned[i]) fits[[i]]$sampling_warning <- TRUE
  }
  fits
}

#' Schedule independent Gibbs chains on local socket workers
#'
#' @param cores Maximum number of local workers.
#' @param G Vector of requested cluster counts, in caller order.
#' @param priors List of Dirichlet shape vectors in requested model order.
#' @param net Validated network list with adjacency A, direction flag and optional
#'   process-local cache.
#' @param init Initialization method or list containing a zero-based starting allocation.
#' @param iterations Number of sweeps to retain after burn-in, per chain.
#' @param nb_rep_init Number of K-means starts per chain.
#' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
#' @param burnin Number of initial sweeps to discard.
#' @param seeds Seeds in chain order.
#' @param sampler Gibbs kernel, either collapsed or uncollapsed.
#' @param sampled Optional callback receiving the cumulative number of completed chains.
#' @param reuse Whether lower models may reuse worker draws and RNG checkpoints.
#' @param evidence Whether to attempt worker-side evidence estimation for the assigned
#'   models.
#' @return Unpacked winning raw fits in the caller's requested model order.
#' @noRd
.parallel_allocations <- function(cores,G,priors,net,init,iterations,nb_rep_init,a0,burnin,seeds,sampler,
                                  sampled=NULL,reuse=FALSE,evidence=FALSE) {
  # Prepare shared deterministic starts before sending the graph to workers.
  eligible <- G[G>1L & G<nrow(net$A)]
  if (!is.null(net$initial_cache) && length(eligible) && is.character(init) && init!="RANDOM") {
    both <- init=="AUTO" || net$directed
    distinct <- .profile_count(net$A,both,net$initial_cache)
    if (init=="HCLUST" && (is.null(net$initial_cache$classes) || min(eligible)<distinct))
      .ward_tree(net$A,both,net$initial_cache)
  }
  workers <- min(cores,as.double(length(G))*length(seeds))
  cl <- parallel::makePSOCKcluster(workers,useXDR=FALSE)
  on.exit(parallel::stopCluster(cl))

  # Use the same package installation (or load_all checkout) as the caller.
  path <- getNamespaceInfo(asNamespace("BayesSBM"),"path")
  # Each worker must update its own library search path.
  paths <- unique(c(dirname(path),.libPaths()))
  setup <- substitute({
    .libPaths(paths)
    if (sparse) loadNamespace("Matrix")
    NULL
  },list(paths=paths,sparse=inherits(net$A,"sparseMatrix")))
  parallel::clusterCall(cl,base::eval,setup)
  if (!file.exists(file.path(path,"Meta","package.rds"))) {
    setup <- substitute({pkgload::load_all(path,export_all=FALSE,quiet=TRUE,compile=FALSE); NULL},
                        list(path=path))
    parallel::clusterCall(cl,base::eval,setup)
  }

  # Earlier larger models can fill the evidence cache through Nobile.
  # Only a new largest G is certain to need its own evidence evaluation.
  previous_max <- c(0L,cummax(G)[-length(G)])
  evidence <- evidence & length(G)>1L & G>previous_max & G>=3L
  if (workers>length(G))
    return(.split_chains(cl,G,priors,net,init,iterations,nb_rep_init,a0,burnin,seeds,sampler,sampled,reuse,evidence))

  # Block probability draws cost roughly G^2 per sweep. Place each larger
  # chain on the least-loaded worker before assigning the smaller ones.
  load <- numeric(workers)
  assignment <- integer(length(G))
  for (i in order(G,decreasing=TRUE)) {
    w <- which.min(load)
    assignment[i] <- w
    load[w] <- load[w]+as.double(G[i])^2
  }
  batches <- split(seq_along(G),assignment)
  waves <- list(batches)
  if (!is.null(sampled)) {
    # Return one chain per worker per round so only the main console writes
    # progress. Keep the adjacency matrix on each worker between rounds.
    parallel::clusterExport(cl,"net",envir=environment())
    net <- NULL
    waves <- split(as.list(order(G,decreasing=TRUE)),ceiling(seq_along(G)/workers))
  }
  fits <- vector("list",length(G))
  done <- 0L
  for (wave in waves) {
    result <- parallel::clusterApply(cl,wave,.sample_batch,G,priors,net,init,iterations,
                                     nb_rep_init,a0,burnin,seeds,RNGkind(),sampler,reuse,evidence)
    indices <- unlist(wave,use.names=FALSE)
    fits[indices] <- lapply(unlist(result,recursive=FALSE,use.names=FALSE),.unpack_worker_fit)
    done <- done+length(indices)
    if (!is.null(sampled)) sampled(done*length(seeds))
  }
  fits
}
