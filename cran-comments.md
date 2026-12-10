## Resubmission of BayesSBM

Version 0.1.0 was submitted on 7 December 2026. Version 0.2.0 adds two
options for selecting a representative clustering from Gibbs draws using
variation of information or Binder loss. The sampled MAP remains the default.
Network and cluster plots use the selected partition.

The `n0` argument now specifies the common Dirichlet prior shape for all
clusters. The `n_dirichlet` argument has been removed. Fitting a single
cluster count now skips the posterior model-probability ranking.

## R CMD check results

On 10 December 2026, `R CMD check --as-cran` on the 0.2.0 source archive
completed on macOS arm64 with R 4.6.2 with 0 errors, 0 warnings and 1 NOTE.
The CRAN incoming feasibility check reported “New submission”.
