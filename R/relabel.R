#' Align a chain to a pivot within exchangeable prior classes
#'
#' Fixed-pivot ECR minimizes Hamming distance to the reference partition.
#' Only labels with the same prior shape may be exchanged.
#'
#' @param samples List of retained zero-based allocations in sweep order.
#' @param pivot Zero-based reference allocation in fitted node order.
#' @param alpha Vector of Dirichlet shapes in cluster-label order.
#' @param return_permutations Whether to attach the draw-specific label maps when labels are
#'   exchangeable.
#' @return List of aligned draws, with an optional cluster-by-draw permutation attribute.
#' @noRd
.align_ecr <- function(samples,pivot,alpha,return_permutations=FALSE) {
  G <- length(alpha)
  labels <- seq_len(G)-1L
  blocks <- split(labels,match(alpha,unique(alpha)))
  blocks <- Filter(function(group) length(group)>1L,blocks)
  if (!length(blocks)) return(samples)
  align_ecr_cpp(samples,as.integer(pivot),G,blocks,return_permutations)
}

