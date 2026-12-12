library(CausalClustering)
opt <- causal_clustering_difference_in_means
eq <- function(x,y,tol=2e-12) stopifnot(length(x)==length(y),max(abs(x-y)) < tol)
fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")

# Compare the sign maximum directly with the published definition.
sign_variance <- function(sizes) {
  k <- length(sizes)
  w <- sizes/sum(sizes)
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),k)))
  centered <- sweep(signs,1,as.vector(signs %*% w),"-")
  max(as.vector(centered^2 %*% w^2))
}
partitions <- function(n,lower=1L) {
  if(n==0L) return(list(integer()))
  if(lower>n) return(list())
  unlist(lapply(seq.int(lower,n),function(s)
    lapply(partitions(n-s,s),function(v)c(s,v))),recursive=FALSE)
}
for(n in 2:10) {
  zz <- Filter(function(v)length(v)>=2,partitions(n))
  labs <- lapply(zz,function(m)rep(seq_along(m),times=m))
  fit <- opt(matrix(0,n,n),1,partitions=labs)
  eq(fit$candidates$variance,vapply(zz,sign_variance,0.0))
  eq(fit$candidates$q,vapply(zz,function(m)sum((m/n)^2),0.0))
  eq(fit$candidates$bias2,rep(0,length(zz)))
}
# All partitions and all signs of a graph with unequal degrees and an isolate.
W <- matrix(0,6,6)
W[cbind(c(1,1,2,3,4),c(2,3,3,4,5))] <- 1
W <- W+t(W)
z <- list(1L)
for(i in 2:6) {
  z <- unlist(lapply(z,function(v)lapply(seq_len(max(v)+1L),function(k)c(v,k))),recursive=FALSE)
}
z <- Filter(function(v)max(v)>=2L,z)
names(z) <- paste0("z",seq_along(z))
ks <- vapply(z,max,1L)
b2 <- vapply(z,function(a)mean(rowSums(W*outer(a,a,"!="))/pmax(1,rowSums(W)))^2,0.0)
q <- vapply(z,function(a)sum((as.numeric(table(a))/6)^2),0.0)
v <- vapply(z,function(a)sign_variance(as.numeric(table(a))),0.0)
target <- c(.25,1.5,6)
source <- c(.3,1,4,9)
bounds <- expand.grid(K=2:6,xi=source)
bounds$lower_bound <- vapply(seq_len(nrow(bounds)),function(i) {
  k <- bounds$K[i]; min((b2+bounds$xi[i]*q)[ks==k])
},0.0)
fit <- opt(W,target,partitions=z,lower_bounds=bounds)
eq(fit$candidates$bias2,b2)
eq(fit$candidates$variance,v)
eq(fit$selected$objective,vapply(target,function(x)min(b2+x*v),0.0))
stopifnot(identical(fit$selected$candidate,names(z)[vapply(target,function(x)which.min(b2+x*v),1L)]),
          all(fit$selected$Gamma>=1))
# Independent one-dimensional convex minimization checks the path LP. Include
# K values with no supplied candidate, singleton intervals and an active size cap.
for(cap in c(Inf,1,1.5)) {
  ok <- vapply(z,function(a)max(table(a))<=floor(cap*6/max(a)),TRUE)
  r <- opt(W,target,partitions=z[ok],k_constraint=is.finite(cap),
           gamma_bar=if(is.finite(cap))cap else 10,lower_bounds=bounds)
  for(k in 2:6) {
    hi <- min(6-k+1,floor(cap*6/k))/6
    if(hi<1/k) {stopifnot(all(is.infinite(r$lower_by_k[as.character(k),]))); next}
    eta <- max((1-hi)^2,1-4*hi^2)
    rows <- bounds$K==k
    for(j in seq_along(target)) {
      objective <- function(a) max(0,bounds$lower_bound[rows]-source*a) + target[j]*eta*a
      expected <- min(objective(1/k),objective(hi))
      if(hi>1/k) expected <- min(expected,stats::optimize(objective,c(1/k,hi),tol=1e-13)$objective)
      eq(r$lower_by_k[as.character(k),j],expected,2e-8)
      stopifnot(expected <= min((b2+target[j]*v)[ok & ks==k])+2e-8)
    }
  }
}
tied <- opt(W,1,partitions=list(first=letters[z[[1]]],second=100*z[[1]]))
stopifnot(tied$selected$candidate=="first",all(tied$clusters[,1]==z[[1]]),
          nrow(tied$lower_by_k)==5L)
shared <- data.frame(xi=1,lower_bound=min(b2+q),K=NA)
stopifnot(is.finite(opt(W,1,partitions=z[1],lower_bounds=shared)$selected$Gamma))
stopifnot(fails(opt(W,1,partitions=rep(1,6))),fails(opt(W,0,partitions=z)),
          fails(opt(W,1,partitions=c(1,1,2,2,NA,3))),fails(opt(W,1,partitions=list())),
          fails(opt(W,1,partitions=z,lower_bounds=data.frame(xi=1,lower_bound=5))),
          fails(opt(matrix(0,1,1),1)), fails(opt(W,1,partitions=z,min_k=1)),
          fails(opt(W,1,partitions=c(1,1,1,1,1,2),k_constraint=TRUE,gamma_bar=1)))
# Exercise the primary API from the network, including all starting K and both
# IPW source weights. Rebuild the candidate library from Algorithm 1 independently.
raw <- list()
for(x in c(1,3)) {
  first <- causal_clustering_algorithm1(W,xi=x,min_k=2,max_k=3,methods="hierarchical",
                                        try_sign_flip=FALSE,seed=1,refinement=FALSE)
  for(s in first$search_result$solutions) {
    k <- s$num_clusters
    raw[[length(raw)+1L]] <- refine_causal_clustering_greedy(W,s$clusters,x,k,k)$clusters
    if(k>2) raw[[length(raw)+1L]] <- refine_causal_clustering_greedy(W,s$clusters,x,2,3)$clusters
  }
}
gen <- opt(W,target,xi_grid=c(1,3),min_k=2,max_k=3,methods="hierarchical",try_sign_flip=FALSE,seed=1)
given <- opt(W,target,partitions=raw,min_k=2,max_k=3)
stopifnot(nrow(gen$candidates)==6L,identical(gen$clusters,given$clusters))
eq(gen$selected$objective,given$selected$objective)

# With four units and an exact balance cap, K=3 is infeasible but K=2 and
# K=4 are feasible. Solve only the latter K-specific SDPs.
path <- matrix(0,4,4)
path[cbind(1:3,2:4)] <- 1
path <- path+t(path)
capfit <- opt(path,1,min_k=2,max_k=4,k_constraint=TRUE,gamma_bar=1,seed=123)
stopifnot(setequal(capfit$candidates$K,c(2,4)),is.infinite(capfit$lower_by_k["3",1]),
          fails(opt(path,1,min_k=3,max_k=3,k_constraint=TRUE,gamma_bar=1)))

# Changing only the estimator on the public entry point preserves IPW and
# gives the Appendix C.5.1 minimum for every target, including interior weights.
main <- causal_clustering_algorithm
dm <- "difference in means"
for (weights in list(1, c(1, 2, 4))) {
  args <- list(W = W, xi = weights, seed = 1, max_k = 3)
  stopifnot(identical(do.call(main, args), do.call(main, c(args, list(estimator = "IPW")))))
}
chosen <- main(W, xi = target, estimator = dm, partitions = z, lower_bounds = bounds)
stopifnot(identical(chosen$clusters, fit$clusters), identical(chosen$selected, fit$selected),
          identical(chosen$lower_by_k, fit$lower_by_k), identical(chosen$objective, fit$selected$objective))
aliases <- list(main(W, xi_grid = target, estimator = dm, partitions = z),
                main(W, calibration = 1 / target, estimator = dm, partitions = z),
                main(W, calibration_grid = 1 / target, estimator = dm, partitions = z))
for (alias in aliases) stopifnot(identical(alias$clusters, chosen$clusters))
endpoints <- main(W, calibration_range = 1 / target[c(1, 3)], estimator = dm, partitions = z)
stopifnot(identical(endpoints$clusters, chosen$clusters[, c(1, 3)]))
scalar <- main(W, xi = target[2], estimator = dm, partitions = z)
stopifnot(identical(scalar$clusters, chosen$clusters[, 2]),
          scalar$selected_k == max(scalar$clusters),
          identical(scalar$components$cluster_sizes, chosen$components$cluster_sizes[[2]]))
eq(scalar$objective, scalar$components$bias^2 + scalar$xi * scalar$components$variance)
same <- main(W, xi = target, xi_grid = c(1, 3), min_k = 2, max_k = 3, seed = 1,
             estimator = dm, methods = "hierarchical", try_sign_flip = FALSE)
stopifnot(identical(same$clusters, gen$clusters), identical(same$selected, gen$selected))
rounded <- main(W, xi = 1, min_k = 2, max_k = 3, estimator = dm, methods = "hierarchical",
                seed = 1, try_sign_flip = FALSE, refinement = FALSE, keep_search_matrices = TRUE)
ipw <- main(W, xi = 1, min_k = 2, max_k = 3, methods = "hierarchical", seed = 1,
            try_sign_flip = FALSE, refinement = FALSE)
starts <- lapply(ipw$search_result$solutions, "[[", "clusters")
unrefined <- opt(W, 1, partitions = starts)
stopifnot(identical(rounded$clusters, unrefined$clusters[, 1]),
          nrow(rounded$candidates) == length(starts), length(rounded$source_fits) == 1L,
          is.matrix(rounded$source_fits[[1]]$search_result$search_matrix))
eq(rounded$candidates$bias2, unrefined$candidates$bias2)
eq(rounded$candidates$variance, unrefined$candidates$variance)
bern <- main(path, xi = 1, estimator = dm, min_k = 3, max_k = 3, k_constraint = TRUE,
             gamma_bar = 1, include_bernoulli = TRUE)
stopifnot(identical(bern$clusters, 1:4), is.infinite(bern$lower_by_k["3", 1]),
          bern$selected$candidate == "bernoulli", bern$Gamma_n >= 1)
cached <- main(path, xi = 1, min_k = 2, max_k = 2, k_constraint = TRUE,
               estimator = dm, keep_search_matrices = TRUE, seed = 1)
stopifnot(is.matrix(cached$source_fits[[1]]$search_result$search_matrix),
          is.null(cached$source_fits[[1]]$search_result$sdp_solutions))
stopifnot(fails(main(W, xi = 1, estimator = "unknown")),
          fails(main(W, xi = 1, xi_grid = 2)), fails(main(W, xi = 1, partitions = z)),
          fails(main(W, xi = 0, estimator = dm)), fails(main(W, xi_range = target, estimator = dm)),
          fails(main(W, xi = 1, xi_grid = 2, partitions = z, estimator = dm)))
