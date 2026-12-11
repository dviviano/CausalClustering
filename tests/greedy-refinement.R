library(CausalClustering)

path_graph <- function(n) 1 * (abs(outer(seq_len(n), seq_len(n), "-")) == 1)
graph <- function(n, a, b) {
  W <- matrix(0, n, n)
  W[cbind(a, b)] <- 1
  W + t(W)
}
canonical <- function(z) match(z, unique(z))
close_to <- function(a, b) isTRUE(all.equal(unname(a), unname(b), tolerance = 1e-10))
risk <- function(W, z, xi) {
  bias <- mean(rowSums(W * outer(z, z, "!=")) / pmax(1, rowSums(W)))
  bias^2 + xi * sum((as.numeric(table(z)) / length(z))^2)
}

# Enumerate the feasible neighborhood independently of the package's gain
# formulas. Check each accepted edit as well as the last partition.
audit <- function(W, labels, result, grid, score, cap = Inf, trace_scale = nrow(W)) {
  z <- canonical(labels)
  tr <- result$trace
  for (j in seq_len(nrow(tr))) {
    best <- score(z)
    consider <- function(candidate) {
      k <- length(unique(candidate))
      if (k %in% grid && max(table(candidate)) <= cap * length(z) / k + 1e-8) {
        best <<- min(best, score(candidate))
      }
    }
    for (i in seq_along(z)) {
      adjacent <- unique(z[W[i, ] != 0])
      for (b in setdiff(adjacent, z[i])) {
        if (sum(z == z[i]) > 1L) consider(replace(z, i, b))
        consider(ifelse(z == z[i], b, z))
      }
    }
    stopifnot(close_to(tr$loss[j], trace_scale * score(z)))
    if (j < nrow(tr)) {
      edit <- tr[j + 1L, ]
      if (edit$step == "move") z[edit$unit] <- edit$to else z[z == edit$from] <- edit$to
      stopifnot(abs(score(z) - best) < 1e-9, edit$gain > 0,
                tr$loss[j + 1L] < tr$loss[j])
    } else {
      stopifnot(abs(score(z) - best) < 1e-9)
    }
  }
  stopifnot(identical(canonical(z), canonical(result$clusters)),
            result$selected_k == length(unique(z)), close_to(result$objective, score(z)))
}
greedy <- refine_causal_clustering_greedy
W <- graph(4, 1, 2)
start <- c("left", "right", "left", "isolated")
f <- greedy(W, start, 0)
stopifnot(f$trace$step[2] == "move", f$trace$unit[2] == 1L)
W <- graph(4, c(1, 1), c(2, 3))
f <- greedy(W, c(1, 2, 2, 3), 1)
stopifnot(f$trace$step[2] == "move", f$trace$unit[2] == 2L)
W <- graph(4, c(1, 1, 1), 2:4)
f <- greedy(W, c(1, 1, 2, 3), 0)
stopifnot(f$trace$step[2] == "merge", f$trace$from[2] == 2L, f$trace$to[2] == 1L)
for (n in c(1L, 5L)) {
  W <- matrix(0, n, n)
  for (z in list(seq_len(n), rep(1L, n))) {
    f <- greedy(W, z, 0)
    stopifnot(nrow(f$trace) == 1L, identical(f$clusters, z), f$objective == 0)
  }
}
bad <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
W <- path_graph(6)
stopifnot(bad(greedy(W, c(NA, 2:6), 1)), bad(greedy(W, 1:5, 1)),
          bad(greedy(W, 1:6, -1)), bad(greedy(W, 1:6, 1, max_k = 2L)),
          bad(greedy(W, c(1, 1, 1, 1, 2, 2), 1, k_constraint = TRUE, gamma_bar = 1)))
for (flag in list(NA, NULL, 0, c(TRUE, FALSE))) {
  stopifnot(bad(causal_clustering_algorithm(W, xi = 1, refinement = flag)))
}
set.seed(241211)
for (j in seq_len(45)) {
  n <- sample(3:9, 1)
  W <- matrix(0, n, n)
  W[upper.tri(W)] <- rbinom(choose(n, 2), 1, 0.35)
  W <- W + t(W)
  z <- sample.int(n, n, replace = TRUE)
  k <- length(unique(z))
  xi <- sample(c(0, 0.2, 1, 3.29, 7), 1)
  lo <- if (j %% 2L == 0L) k else 1L
  cap <- max(table(z)) * k / n
  constrained <- j %% 3L == 0L
  result <- greedy(W, z, xi, min_k = lo, max_k = k,
                   k_constraint = constrained, gamma_bar = cap)
  audit(W, z, result, lo:k, function(a) risk(W, a, xi), if (constrained) cap else Inf)
  # Artificial positive endpoint bounds exercise changes in the worst endpoint.
  x <- c(0.25, 6)
  bounds <- c(0.09, 1.3)
  endpoint <- CausalClustering:::greedy_partition(W, z, x, lo:k, Inf, bounds)
  audit(W, z, endpoint, lo:k, function(a) max(risk(W, a, x) / bounds), trace_scale = 1)
}

W <- path_graph(8)
for (engine in c("spectral", "sdp")) {
  if (engine == "sdp" && !requireNamespace("sdpt3r", quietly = TRUE)) next
  args <- list(W = W, xi = 0.1, engine = engine, seed = 123L, methods = "hierarchical",
               min_k = 2L, max_k = 4L)
  old <- do.call(causal_clustering_algorithm, c(args, list(refinement = FALSE)))
  f <- do.call(causal_clustering_algorithm, args)
  on <- do.call(causal_clustering_algorithm, c(args, list(refinement = TRUE)))
  stopifnot(identical(f, on), is.null(old$refinement),
            identical(old$clusters, f$refinement$initial_clusters),
            old$selected_k == f$refinement$initial_k, close_to(old$objective, f$refinement$initial_objective),
            identical(old$search_result$objectives, f$search_result$objectives),
            identical(f$clusters, f$search_result$clusters),
            identical(f$components, clustering_objective_components(W, f$clusters)),
            identical(old$sdp_lower_bounds, f$sdp_lower_bounds))
  audit(W, old$clusters, c(f[c("clusters", "objective", "selected_k")], list(trace = f$refinement$trace)),
        2:4, function(a) risk(W, a, 0.1))
  if (engine == "sdp") {
    stopifnot(close_to(f$Gamma_n, f$objective / old$sdp_lower_bound), f$certificate_valid)
  } else stopifnot(is.na(f$Gamma_n), !f$certificate_valid)
}
for (on in c(TRUE, FALSE)) {
  sim <- run_single_network(123L, W = W, xi_seq = 1, min_k = 2L, max_k = 3L,
                            engine = "spectral", refinement = on)
  fit <- sim$clusters$causal[[1L]]
  stopifnot(identical(!is.null(fit$refinement), on),
            close_to(fit$objective, sim$results$objective_minimax),
            sim$results$num_clusters_causal == fit$selected_k)
}
bernoulli <- causal_clustering_algorithm(W, xi = 100, min_k = 2L, max_k = 2L,
                                         engine = "spectral", methods = "hierarchical",
                                         include_bernoulli = TRUE)
stopifnot(bernoulli$selected_k == nrow(W), bernoulli$selected_method == "bernoulli",
          nrow(bernoulli$refinement$trace) == 1L)
if (requireNamespace("sdpt3r", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
  f <- adaptive_causal_clustering(W, xi_range = c(0.3, 2), min_k = 2, max_k = 4,
                                  k_constraint = TRUE, gamma_bar = 2, seed = 1)
  off <- causal_clustering_algorithm(W, xi_grid = c(0.3, 1, 2), min_k = 2, max_k = 4,
                                     k_constraint = TRUE, gamma_bar = 2, seed = 1, refinement = FALSE)
  stopifnot(identical(f$refinement$initial_clusters, off$clusters),
            identical(f$rho_values, off$rho_values),
            close_to(unname(f$endpoint_objectives), risk(W, f$clusters, f$xi_range)))
  audit(W, off$clusters, c(f[c("clusters","objective","selected_k")], list(trace = f$refinement$trace)),
        2:4, function(a) max(risk(W, a, f$xi_range) / f$endpoint_lower_bounds),
        cap = 2, trace_scale = 1)
}

# The only partition of one unit has zero bias, unit variance and endpoint
# regret one. The exact solution also supplies certificates for retained SDPs.
for (n in 1:3) {
  W <- path_graph(n)
  single <- causal_clustering_algorithm(W, xi = 1, engine = "spectral", methods = "hierarchical")
  stopifnot(length(single$clusters) == n, single$selected_k == min(n, 2L))
}
if (requireNamespace("sdpt3r", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
  W <- matrix(0, 1, 1)
  for (on in c(FALSE, TRUE)) {
    for (cap in c(FALSE, TRUE)) {
      one <- causal_clustering_algorithm(W, xi = 0.75, k_constraint = cap,
                                         keep_sdp_solutions = TRUE, refinement = on)
      sdp <- one$search_result$sdp_solutions[[1L]]
      stopifnot(identical(one$clusters, 1L), one$objective == 0.75, one$Gamma_n == 1,
                sdp$pobj == sdp$dobj, one$certificate_valid,
                length(sdp$y) == 3L + 2L * cap)
      robust <- causal_clustering_algorithm(W, xi_range = c(0.25, 3),
                                            keep_sdp_solutions = TRUE, refinement = on)
      stopifnot(identical(robust$clusters, 1L), robust$objective == 1,
                robust$regret_sdp$pobj == robust$regret_sdp$dobj)
    }
  }
}

# A finite variance-dominated objective can have an overflowing numerator.
W <- path_graph(8L)
z <- c(rep(1L, 7L), 2L)
g <- greedy(W, z, 1e308, min_k = 2L, max_k = 2L)
stopifnot(identical(sort(as.integer(table(g$clusters))), c(4L, 4L)),
          is.finite(g$objective), g$objective < risk(W, z, 1e308),
          identical(attr(g$trace, "loss_scale"), "objective"), all(diff(g$trace$loss) < 0))

if (requireNamespace("sdpt3r", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
  W <- path_graph(4L)
  zero <- causal_clustering_algorithm(W, xi = 0, min_k = 1L, max_k = 3L, seed = 1,
                                      methods = "hierarchical")
  stopifnot(zero$objective == 0, zero$Gamma_n == 1, zero$certificate_valid)
  positive <- search_causal_clustering(W, xi = 1, min_k = 2L, max_k = 2L, seed = 1,
                                       methods = "hierarchical", refinement = FALSE)
  positive$sdp_lower_bound <- positive$objective + 1e-6
  rechecked <- CausalClustering:::refine_selected_partition(W, positive, 1, 2L)
  stopifnot(is.na(rechecked$Gamma_n), !rechecked$certificate_valid,
            identical(rechecked$sdp_lower_bound, positive$sdp_lower_bound))
}
