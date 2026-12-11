library(CausalClustering)

if (requireNamespace("sdpt3r", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
  # Six-node cycle with xi = 1. The exact SDP values distinguish all switches.
  distance <- abs(outer(seq_len(6L), seq_len(6L), "-"))
  W <- 1 * (distance == 1L | distance == 5L)
  cases <- data.frame(
    size = c(FALSE, FALSE, TRUE, TRUE),
    box = c(FALSE, TRUE, FALSE, TRUE),
    bound_k2 = c(1/4, 5/9, 9/16, 9/16),
    bound_k3 = c(1/4, 5/9, 4/9, 5/9)
  )
  tolerance <- 1e-6
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    fit <- causal_clustering_algorithm(
      W, xi = 1, min_k = 2, max_k = 3, seed = 1, methods = "hierarchical",
      k_constraint = case$size, box_constraints = case$box, keep_sdp_solutions = TRUE
    )
    stopifnot(max(abs(fit$sdp_lower_bounds - c(case$bound_k2, case$bound_k3))) < tolerance)
    for (sdp in fit$search_result$sdp_solutions) {
      # n unit-diagonal rows, two epigraph rows, two size rows, one row per i < j.
      expected_rows <- nrow(W) + 2L + 2L * case$size + choose(nrow(W), 2L) * case$box
      stopifnot(length(sdp$y) == expected_rows)
      if (case$box) stopifnot(min(sdp$X_matrix) >= -tolerance)
    }
  }

  default_fit <- causal_clustering_algorithm(W, xi = 1, min_k = 3, max_k = 3, seed = 1)
  stopifnot(abs(default_fit$sdp_lower_bound - 5/9) < tolerance)

  for (box in c(FALSE, TRUE)) {
    fit <- causal_clustering_algorithm(
      W, xi_range = c(0.5, 2), min_k = 2, max_k = 3, seed = 1,
      box_constraints = box, keep_sdp_solutions = TRUE
    )
    expected_bounds <- if (box) c(5/16, 11/12) else c(1/4, 1/4)
    stopifnot(max(abs(fit$endpoint_lower_bounds - expected_bounds)) < tolerance)
    stopifnot(length(fit$regret_sdp$y) == nrow(W) + 4L + choose(nrow(W), 2L) * box)
    if (box) stopifnot(min(fit$regret_sdp$X_matrix) >= -tolerance)
  }
}
