
<!-- README.md is generated from README.Rmd. -->

# BayesSBM

BayesSBM fits Bernoulli stochastic block models to directed and
undirected networks in R. It samples cluster assignments and compares
candidate numbers of clusters using their estimated marginal
likelihoods. Supply an `igraph` graph or a binary adjacency matrix,
including a sparse matrix.

## Install from GitHub

Run these commands in R or the RStudio Console. Setting
`build_vignettes = TRUE` also installs the Karate club vignette.

``` r
# Run once if you need remotes
install.packages("remotes")

remotes::install_github("m-metodiev/BayesSBM", dependencies = TRUE, build_vignettes = TRUE)
```

BayesSBM contains C++ code. Installing from source requires a C++
compiler, such as the Xcode Command Line Tools on macOS or Rtools on
Windows.

## Zachary’s karate club

Wayne Zachary recorded friendships among 34 karate club members before a
dispute split the club. The observed split lets us compare the factions
people joined with the clusters inferred from friendships alone.
[Zachary (1977)](https://doi.org/10.1086/jar.33.4.3629752)

``` r
library(BayesSBM)
club <- igraph::make_graph("Zachary")
```

<details>

<summary>

Label the two leaders and the observed factions in the graph
</summary>

``` r
# Member IDs follow Table 3 of Zachary (1977).
hi_members <- c(1:9, 11:14, 17, 18, 20, 22)
affiliation <- ifelse(seq_len(igraph::vcount(club)) %in% hi_members, "H", "O")
leaders <- c(1L, 34L)
is_leader <- seq_len(igraph::vcount(club)) %in% leaders

igraph::V(club)$label <- replace(affiliation, leaders, c("Mr. Hi", "Officer"))
igraph::V(club)$color <- ifelse(affiliation == "H", "#85BDE0", "#F0BD57")
igraph::V(club)$shape <- ifelse(is_leader, "rectangle", "circle")
igraph::V(club)$size <- ifelse(is_leader, 27, 14)
igraph::V(club)$label.color <- "#172E39"
igraph::V(club)$label.cex <- 0.85
```

</details>

The rectangles mark the leaders. **H** and **O** show which members
joined Mr. Hi and the Officer, respectively.

``` r
plot(club)
```

<img src="man/figures/README-observed-network-1.png" alt="Friendships among 34 club members. H and O mark the observed factions. The two leaders are drawn as rectangles."  />

## Fit the network

``` r
fits <- ClustSBM(club)
#> The most likely number of clusters, assuming a uniform prior, is 6.
#>  G posterior_probability
#>  6                30.94%
#>  7                24.72%
#>  8                17.93%
```

By default, `ClustSBM()` fits 2 through 20 clusters and prints the three
most likely counts under a uniform prior. For this graph it initializes
the chains with K-means. Above 1,000 nodes it uses mini-batch K-means.
The default uncollapsed sampler returns draws of the cluster proportions
and block edge probabilities. Use `sampler = "collapsed"` to integrate
out these parameters.

``` r
plot(fits)
```

<img src="man/figures/README-network-1.png" alt="The Karate network colored and shaped by inferred cluster. The node labels show the observed factions."  />

Colors and shapes show the inferred clusters for the most likely count.
The node labels still show the observed factions. For networks with 100
or more nodes, the same command displays a cluster atlas.

## Explore the six-cluster fit

The metagraph represents each cluster as a circle. Thicker edges
indicate a higher fraction of observed friendships among the possible
pairs.

``` r
plot_metagraph(fits, 6)
```

<img src="man/figures/README-metagraph-1.png" alt="Metagraph with six numbered clusters and edges weighted by observed friendship density."  />

The connectivity matrix shows the same fractions as percentages. The
**Nodes** column gives the number of members assigned to each cluster. A
singleton cluster has a diagonal of 100% by convention.

``` r
plot_connectivity_matrix(fits, 6)
```

<img src="man/figures/README-connectivity-matrix-1.png" alt="Six-cluster connectivity matrix with friendship percentages and member counts."  />

To open the installed vignette in R:

``` r
vignette("gibbs-sampling", package = "BayesSBM")
```
