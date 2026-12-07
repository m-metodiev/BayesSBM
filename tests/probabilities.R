library(BayesSBM)
fits <- ClustSBM(igraph::make_ring(6), G = c(5,2,6),
                 iterations = 5, burnin = 0, estimate_evidence = FALSE)
G <- c(5L,2L,6L)
for (i in seq_along(G)) fits[[i]]$log_marginal_likelihood <- -100000 + log(i)
equal <- function(x,y) isTRUE(all.equal(x,y,tolerance=1e-10))
p <- probabilities(fits)
stopifnot(identical(names(p), c("G", "posterior_probability")), identical(p$G,G),
          equal(p$posterior_probability, (1:3) / 6),
          identical(probabilities(fits[[1]])$posterior_probability, 1))

# The fourth count ranks first. Rounding happens only after ranking.
one <- ClustSBM(igraph::make_ring(6), G = 1, iterations = 5, burnin = 0,
                estimate_evidence = FALSE)
four_fits <- c(as.list(fits), list(one))
weights <- c(25.001, 25.002, 24.994, 25.003)
for (i in seq_along(four_fits)) four_fits[[i]]$log_marginal_likelihood <- log(weights[i])
lines <- capture.output(full <- probabilities(four_fits))
stopifnot(identical(lines, capture.output(probabilities(four_fits))),
          identical(full$G, c(G, 1L)),
          equal(full$posterior_probability, weights / sum(weights)),
          identical(lines[1], "The most likely number of clusters, assuming a uniform prior, is 1."),
          identical(strsplit(trimws(lines[2]), "[[:space:]]+")[[1]], names(full)),
          identical(strsplit(trimws(lines[-c(1, 2)]), "[[:space:]]+"),
                    list(c("1", "25.00%"), c("2", "25.00%"), c("5", "25.00%"))),
          length(capture.output(probabilities(four_fits[[4]]))) == 3L)
custom <- capture.output(probabilities(four_fits, prior = c(1, 0, 0, 0)))
stopifnot(identical(custom[1], "The most likely number of clusters, assuming the supplied prior, is 5."))

# Named and positional weights agree even for nonconsecutive counts in fit order.
w <- c(3,0,1)
named <- c("2"=0,"5"=3,"6"=1)
weighted <- probabilities(fits,w)
stopifnot(identical(weighted, probabilities(fits,named)),
          equal(weighted$posterior_probability, c(0.5, 0, 0.5)),
          equal(probabilities(fits,function(g) dpois(g,5)),
                probabilities(fits,log_prior=function(g) dpois(g,5,log=TRUE))),
          equal(probabilities(fits,c(1e308,1e308,0))$posterior_probability,
                c(1, 2, 0) / 3),
          equal(probabilities(fits,log_prior=c(-40001,-Inf,-40000))$posterior_probability,
                c(exp(-1),0,3)/(exp(-1)+3)))

# Unavailable evidence may only be ignored for a count given zero prior mass.
fits[[2]]$log_marginal_likelihood <- NULL
stopifnot(identical(probabilities(fits,w), weighted),
          inherits(try(probabilities(fits), silent=TRUE),"try-error"))
for (bad in list(-w, c(0,0,0), 1:2, c(NA,1,1), c("5"=1,"5"=2,"6"=3)))
  stopifnot(inherits(try(probabilities(fits,bad),silent=TRUE),"try-error"))
stopifnot(inherits(try(probabilities(fits,w,log(w)),silent=TRUE),"try-error"),
          inherits(try(probabilities(fits,log_prior=rep(-Inf,3)),silent=TRUE),"try-error"),
          inherits(try(probabilities(fits[c(1,1)]),silent=TRUE),"try-error"))
