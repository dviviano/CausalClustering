#' Greedy refinement of a rounded causal clustering
#'
#' Starting from the supplied partition, move one unit to a neighboring
#' cluster or merge two adjacent clusters. Take the largest feasible decrease
#' in squared bias plus `xi` times variance until no improving edit remains.
#'
#' @param W Adjacency matrix, processed as in [causal_clustering_algorithm()].
#' @param clusters Starting cluster labels, one per row of `W`.
#' @param xi Nonnegative scalar calibration.
#' @param min_k,max_k Inclusive bounds on the number of clusters. Set both
#'   to the same value for a fixed-K search.
#' @param k_constraint Whether to enforce the maximum cluster size after each edit.
#' @param gamma_bar Maximum cluster size as a multiple of `n / K`, evaluated
#'   at the number of clusters after the edit.
#' @return A list with the final `clusters`, `selected_k`, `objective` and its
#'   `components`. The `trace` records the starting partition's loss and each
#'   accepted edit. Its `loss` and `gain` are on the paper's scale of n times
#'   the package objective. If the starting loss overflows on this scale,
#'   the trace uses the package objective and its `loss_scale` attribute is
#'   `"objective"`. Edit IDs refer to the starting labels in order of
#'   first appearance. Returned cluster labels are consecutive integers.
#' @details Moves leave a nonempty source cluster. Gains within 1e-9 on the
#'   scale of n squared times the objective are tied. Ties favor a move,
#'   then unit and destination order. Tied mergers use the first crossing
#'   edge from the lower cluster ID, as in the four applications.
#' @export
refine_causal_clustering_greedy <- function(W, clusters, xi, min_k = 1L,
                                           max_k = nrow(W), k_constraint = FALSE,
                                           gamma_bar = 10) {
  W <- validate_adjacency_matrix(W)
  xi <- validate_xi(xi)
  n <- nrow(W)
  if (n < 1L || !is.atomic(clusters) || !is.null(dim(clusters)) ||
      !is_valid_cluster_vector(clusters, n)) {
    stop("Supply one nonmissing cluster label per unit on a nonempty graph.", call. = FALSE)
  }
  grid <- validate_k_range(min_k, max_k, n)
  gamma_bar <- validate_gamma_bar(gamma_bar)
  if (!is.logical(k_constraint) || length(k_constraint) != 1L || is.na(k_constraint)) {
    stop("`k_constraint` must be TRUE or FALSE.", call. = FALSE)
  }
  k <- length(unique(clusters))
  if (!(k %in% grid) || (k_constraint && !cluster_size_constraint_ok(clusters, k, n, gamma_bar))) {
    stop("The starting partition must satisfy the requested K and size constraints.", call. = FALSE)
  }
  greedy_partition(W, clusters, xi, grid, if (k_constraint) gamma_bar else Inf)
}

validate_refinement <- function(refinement) {
  if (!is.logical(refinement) || length(refinement) != 1L || is.na(refinement)) {
    stop("`refinement` must be TRUE or FALSE.", call. = FALSE)
  }
  refinement
}

# Each cut edge contributes the sum of the inverse degrees of its endpoints
# to B. An edit removing cut weight d saves (2B - d)d in the squared bias
# numerator. The size penalty changes by xi times the change in Q = sum(n_k^2).
greedy_partition <- function(W, clusters, xi, k_grid, gamma_bar, bounds = NULL) {
  n <- nrow(W)
  n_squared <- as.double(n)^2
  z <- canonicalize_clusters(clusters)
  directed <- W / pmax(1, rowSums(W))
  weights <- directed + t(directed)
  edges <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  edge_weight <- weights[edges]
  # For extremely large finite calibrations the numerator can exceed double
  # precision's range even when the design objective is representable.
  scale <- if (max(xi) > .Machine$double.xmax / (4 * n_squared)) max(xi) else 1
  penalty <- xi / scale
  tol <- 1e-9 / scale

  trace_loss <- function(labels) {
    cut <- labels[edges[, 1L]] != labels[edges[, 2L]]
    numerator <- sum(edge_weight[cut])^2 / scale + penalty * sum(tabulate(labels)^2)
    if (is.null(bounds)) numerator / n else max(numerator / bounds) / n_squared
  }
  trace_row <- function(step, unit, from, to, loss, gain) {
    data.frame(step = step, unit = unit, from = from, to = to, K = length(unique(z)),
               loss = loss * trace_multiplier, gain = gain * trace_multiplier)
  }
  loss <- trace_loss(z)
  trace_multiplier <- scale
  if (is.null(bounds) && !is.finite(loss * scale)) trace_multiplier <- scale / n
  path <- list(trace_row("initial", NA_integer_, NA_integer_, NA_integer_, loss, 0))

  repeat {
    active <- sort(unique(z))
    k <- match(z, active)
    sizes <- as.double(tabulate(k))
    count <- length(active)
    # D[i,b] is the incident weight from i to cluster b. E[a,b] is the
    # weight of all edges between clusters a and b.
    D <- t(rowsum(weights, k, reorder = TRUE))
    E <- rowsum(D, k, reorder = TRUE)
    B <- sum(E[upper.tri(E)])
    if (!is.null(bounds)) {
      endpoint_loss <- (B^2 / scale + penalty * sum(sizes^2)) / bounds
      slack <- max(endpoint_loss) - endpoint_loss
    }
    gain <- function(cut_drop, size_increase) {
      bias_gain <- (2 * B - cut_drop) * cut_drop / scale
      first <- bias_gain - penalty[1L] * size_increase
      if (is.null(bounds)) return(first)
      # The new worst endpoint can differ from the current worst endpoint.
      second <- bias_gain - penalty[2L] * size_increase
      pmin(slack[1L] + first / bounds[1L], slack[2L] + second / bounds[2L])
    }
    merge <- gain(E, 2 * outer(sizes, sizes))
    merge[!upper.tri(merge) | E <= 0] <- -Inf
    if (!((count - 1L) %in% k_grid)) {
      merge[] <- -Inf
    } else if (is.finite(gamma_bar)) {
      merge[outer(sizes, sizes, "+") > gamma_bar * n / (count - 1L) + 1e-8] <- -Inf
    }

    own <- cbind(seq_len(n), k)
    move <- gain(D - D[own], 2 * outer(sizes[k], sizes, function(a, b) b - a + 1))
    move[D <= 0 | sizes[k] <= 1] <- -Inf
    move[own] <- -Inf
    if (is.finite(gamma_bar)) {
      move[, sizes + 1 > gamma_bar * n / count + 1e-8] <- -Inf
    }

    best_move <- max(move)
    best_merge <- max(merge)
    if (max(best_move, best_merge) <= tol) break
    if (best_move >= best_merge - tol && best_move > tol) {
      # Transposing gives priority to unit, then to destination cluster.
      candidates <- t(move)
      ij <- which(candidates >= best_move - tol & candidates > tol, arr.ind = TRUE)[1L, ]
      unit <- ij[2L]
      from <- k[unit]
      to <- ij[1L]
      next_z <- z
      next_z[unit] <- active[to]
      step <- "move"
    } else {
      pairs <- which(merge >= best_merge - tol & merge > tol, arr.ind = TRUE)
      chosen <- 1L
      if (nrow(pairs) > 1L) {
        keys <- t(apply(pairs, 1L, function(pair) {
          v <- which(k == pair[1L] & D[, pair[2L]] > 0)[1L]
          u <- which(k == pair[2L] & W[v, ] > 0)
          c(v, min(pmin(u, v) * (n + 1) + pmax(u, v)))
        }))
        chosen <- order(keys[, 1L], keys[, 2L])[1L]
      }
      from <- pairs[chosen, 2L]
      to <- pairs[chosen, 1L]
      next_z <- z
      next_z[k == from] <- active[to]
      unit <- NA_integer_
      step <- "merge"
    }
    next_loss <- trace_loss(next_z)
    if (next_loss >= loss) break
    z <- next_z
    path[[length(path) + 1L]] <- trace_row(step, unit, active[from], active[to],
                                          next_loss, loss - next_loss)
    loss <- next_loss
  }

  clusters <- canonicalize_clusters(z)
  components <- clustering_objective_components(W, clusters)
  risks <- components$bias^2 + xi * components$variance
  trace <- do.call(rbind, path)
  if (trace_multiplier != scale) attr(trace, "loss_scale") <- "objective"
  list(clusters = clusters, selected_k = components$num_clusters,
       objective = if (is.null(bounds)) risks else max(risks / bounds),
       components = components, trace = trace)
}

# The search tables always describe the original rounding candidates. Only
# the selected partition is refined, as in the empirical implementation.
refine_selected_partition <- function(W, fit, xi, grid, bounds = NULL) {
  if (isTRUE(fit$include_bernoulli)) grid <- c(grid, nrow(W))
  refined <- greedy_partition(W, fit$clusters, xi, grid,
                              if (isTRUE(fit$k_constraint)) fit$gamma_bar else Inf,
                              bounds)
  fit$refinement <- list(initial_clusters = fit$clusters, initial_k = fit$selected_k,
                         initial_objective = fit$objective, trace = refined$trace)
  fit$clusters <- refined$clusters
  fit$selected_k <- refined$selected_k
  fit$objective <- refined$objective
  fit$components <- refined$components
  if (is.null(bounds)) {
    bound <- fit$sdp_lower_bound
    # At zero loss, nonnegativity proves exact optimality. Otherwise a
    # numerical SDP bound above the feasible loss cannot certify a ratio.
    ratio <- if (identical(fit$engine, "sdp") && fit$objective == 0) {
      1
    } else if (is.finite(bound) && bound > 0 && bound <= fit$objective) {
      fit$objective / bound
    } else {
      NA_real_
    }
    fit$Gamma_n <- fit$approximation_error <- ratio
    fit$certificate_valid <- identical(fit$engine, "sdp") &&
      !isTRUE(fit$include_bernoulli) && is.finite(ratio)
  } else {
    fit$endpoint_objectives <- refined$components$bias^2 + xi * refined$components$variance
    names(fit$endpoint_objectives) <- c("lower", "upper")
  }
  fit
}
