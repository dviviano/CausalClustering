# Exact fixed-K model and SDP warm starts -----------------------------------

refinement_graph <- function(W) {
  n <- nrow(W)
  edges <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  degree <- pmax(1, rowSums(W))
  weight <- (1 / degree[edges[, 1L]] + 1 / degree[edges[, 2L]]) / n
  list(n = n, edges = edges, weight = weight)
}

refinement_risk <- function(graph, labels, xi) {
  sizes <- tabulate(labels)
  cut <- labels[graph$edges[, 1L]] != labels[graph$edges[, 2L]]
  xi * sum((sizes / graph$n)^2) + sum(graph$weight[cut])^2
}

refinement_start <- function(graph, k, cap, candidates, xi) {
  n <- graph$n
  valid <- function(x) is.atomic(x) && is.null(dim(x)) &&
    length(x) == n && !anyNA(x) && length(unique(x)) == k
  candidates <- lapply(Filter(valid, candidates), canonicalize_clusters)
  if (!length(candidates)) {
    sizes <- rep(n %/% k, k) + (seq_len(k) <= n %% k)
    return(list(labels = rep(seq_len(k), sizes), source = "balanced"))
  }
  scores <- vapply(candidates, function(x) refinement_risk(graph, x, xi), numeric(1))
  feasible <- vapply(candidates, function(x) max(tabulate(x, k)) <= cap, logical(1))
  if (any(feasible)) {
    best <- which(feasible)[which.min(scores[feasible])]
    return(list(labels = candidates[[best]], source = "sdp_rounding"))
  }

  labels <- candidates[[which.min(scores)]]
  sizes <- tabulate(labels, k)
  for (group in which(sizes > cap)) {
    members <- which(labels == group)
    for (unit in members[seq.int(cap + 1L, length(members))]) {
      to <- which.min(sizes)
      labels[unit] <- to
      sizes[to] <- sizes[to] + 1L
      sizes[group] <- sizes[group] - 1L
    }
  }
  list(labels = canonicalize_clusters(labels), source = "repaired_sdp_rounding")
}

refinement_model <- function(graph, k, cap, xi, labels) {
  n <- graph$n
  m <- nrow(graph$edges)
  # Column order: binary memberships by cluster, edge cuts, cluster sizes, bias.
  membership <- seq_len(n * k)
  cut <- n * k + seq_len(m)
  size <- n * k + m + seq_len(k)
  bias <- n * k + m + k + 1L
  unit <- rep(seq_len(n), k)
  group <- rep(seq_len(k), each = n)
  edge <- rep(seq_len(m), k)
  offset <- rep((seq_len(k) - 1L) * n, each = m)
  left <- graph$edges[edge, 1L] + offset
  right <- graph$edges[edge, 2L] + offset

  # For every edge and group, d >= x_i - x_j and d <= 2 - x_i - x_j.
  # One-hot membership makes d exactly the cut indicator, including at xi = 0.
  lower_row <- n + k + seq_along(edge)
  upper_row <- n + k + length(edge) + seq_along(edge)
  bias_row <- n + k + 2L * length(edge) + 1L
  A <- Matrix::sparseMatrix(
    i = c(unit, n + group, n + seq_len(k), rep(lower_row, 3), rep(upper_row, 3),
          rep(bias_row, m + 1L)),
    j = c(membership, membership, size, left, right, cut[edge], left, right,
          cut[edge], cut, bias),
    x = c(rep(1, length(membership)), rep(-1, length(membership)), rep(1, k),
          rep(c(1, -1, -1), each = length(edge)), rep(1, 3L * length(edge)),
          -graph$weight, 1),
    dims = c(bias_row, bias)
  )
  Q <- Matrix::sparseMatrix(i = c(size, bias), j = c(size, bias),
                            x = c(rep(xi / n^2, k), 1), dims = c(bias, bias))
  upper <- c(rep(1, n * k + m), rep(cap, k), 1)
  # Every partition can be labelled in order of first appearance.
  upper[membership[unit < group]] <- 0
  crossing <- labels[graph$edges[, 1L]] != labels[graph$edges[, 2L]]
  list(A = A, Q = Q, obj = numeric(bias), modelsense = "min",
       vtype = c(rep("B", n * k), rep("C", m + k + 1L)),
       lb = c(numeric(n * k + m), rep(1, k), 0), ub = upper,
       rhs = c(rep(1, n), numeric(k + length(edge)), rep(2, length(edge)), 0),
       sense = c(rep("=", n + k), rep("<", 2L * length(edge)), "="),
       start = c(as.numeric(labels[unit] == group), as.numeric(crossing),
                 tabulate(labels, k), sum(graph$weight[crossing])))
}

# Re-evaluate retained SDP dual multipliers on the supplied graph. The existing
# fit's scalar SDP objective is a primal iterate. It is only a diagnostic here.
refinement_sdp_bound <- function(raw, graph, xi, k, gamma_bar) {
  if (is.null(raw$y)) return(NA_real_)
  n <- graph$n
  size <- isTRUE(raw$k_constraint)
  box <- isTRUE(raw$box_constraints)
  y <- as.numeric(raw$y)
  count <- n + 2L + 2L * size
  if (length(y) != count + choose(n, 2L) * box || any(!is.finite(y))) return(NA_real_)
  a <- y[n + 2L]
  d <- y[seq_len(n)]
  p <- if (size) max(0, y[n + 3L]) else 0
  q <- if (size) max(0, -y[n + 4L]) else 0
  B <- matrix((xi - p + q) / n^2, n, n)
  diag(B) <- diag(B) - d
  B[graph$edges] <- B[graph$edges] - a * graph$weight / 2
  if (box) {
    upper <- upper.tri(B)
    B[upper] <- B[upper] - pmax(0, y[count + seq_len(choose(n, 2L))]) / 2
  }
  B[lower.tri(B)] <- t(B)[lower.tri(B)]
  if (any(!is.finite(B))) return(NA_real_)
  # z^2 >= a*z - a^2/4. The remaining matrix term is <B,X>, with
  # X PSD and trace(X)=n. Any PSD factor F F' can be subtracted before
  # bounding the residual's smallest eigenvalue by Gershgorin.
  eig <- eigen(B, symmetric = TRUE)
  F <- sweep(eig$vectors, 2L, sqrt(pmax(0, eig$values)), "*")
  residual <- B - tcrossprod(F)
  diagonal <- diag(residual)
  diag(residual) <- 0
  correction <- n * min(diagonal - rowSums(abs(residual)))
  offset <- a * sum(graph$weight) - a^2 / 4 + sum(d) + (p - q * gamma_bar) / k
  scale <- 1 + sum(abs(B)) + sum(abs(d)) + abs(a) + a^2 + p + q * gamma_bar
  offset + correction - 64 * .Machine$double.eps * (n + 1)^2 * scale
}

refinement_gap <- function(upper, lower) {
  if (upper == 0) return(0)
  if (lower <= 0) return(Inf)
  max(0, (upper - lower) / lower)
}

refinement_solver <- function(backend) {
  if (backend == "R") {
    if (!requireNamespace("gurobi", quietly = TRUE)) {
      stop("The native backend requires the Gurobi R package and an active license.")
    }
    return(gurobi::gurobi)
  }
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("The Python backend requires reticulate and a Python environment with gurobipy, numpy and scipy.")
  }
  path <- system.file("python", package = "CausalClustering", mustWork = TRUE)
  reticulate::import_from_path("causal_clustering_gurobi", path = path)$solve
}

#' Refine a fixed-calibration SDP clustering with Gurobi
#'
#' @description Warm-start an exact convex MIQP for each admissible cluster
#' count using the rounded partitions in an existing SDP fit. This is a
#' separate, optional call. All counts share a wall-clock time budget.
#' @param W Adjacency matrix used for the fit, in the same vertex order.
#' @param fit Output of `causal_clustering_algorithm()` with scalar calibration,
#'   `causal_clustering_algorithm1()`, or `search_causal_clustering()`.
#' @param time_limit Nonnegative seconds across all K, or `Inf`. Zero returns
#'   the initialized incumbents and bounds. Setup and solver finalization
#'   can finish after the deadline.
#' @param epsilon Target for the global relative error `U/L - 1`. Zero
#'   requests exact optimization to solver precision. Default is 0.01.
#' @param backend `"R"` uses the native Gurobi R package. `"python"` uses
#'   Gurobi through reticulate, gurobipy, NumPy and SciPy. Both solve the same
#'   model and require a Gurobi license appropriate to the model size.
#' @param xi Scalar calibration. Defaults to the value in the fit. Supply it
#'   explicitly for a direct search result that did not retain its calibration.
#' @details Each cluster has size between one and floor(gamma_bar n/K). If the
#'   fit included the Bernoulli design, the singleton partition also competes.
#'   The initial lower bound is at least xi/K. With
#'   `keep_sdp_solutions = TRUE`, saved dual multipliers can strengthen it.
#'   Each solver call adds its best bound. The global lower bound is the
#'   minimum across all feasible K, including unvisited K.
#' @return A list with the best `clusters`, `selected_k`, recomputed
#'   `objective` (upper bound U), `lower_bound` (L), `epsilon` (U/L - 1),
#'   `Gamma_n` (1 + epsilon), `absolute_gap`, `target_met`, `stop_reason`,
#'   elapsed seconds, and `per_k` diagnostics. The per-K table includes the
#'   start, incumbent, bounds, raw Gurobi MIP gap, status, runtime and node
#'   count. Gurobi divides its gap by its incumbent. For positive U and
#'   zero L the paper's epsilon is infinite. An attained zero objective
#'   certifies optimality. An entirely infeasible grid has missing bounds
#'   and no partition. A solver error preserves the best feasible starts
#'   and reports its message. Returned certificates use floating-point
#'   solver bounds and tolerances.
#' @export
refine_causal_clustering_gurobi <- function(W, fit, time_limit, epsilon = 0.01,
                                            backend = c("R", "python"), xi = NULL) {
  start_time <- proc.time()[["elapsed"]]
  elapsed <- function() unname(proc.time()[["elapsed"]] - start_time)
  backend <- match.arg(backend)
  if (!is.numeric(time_limit) || length(time_limit) != 1L || is.na(time_limit) || time_limit < 0) {
    stop("`time_limit` must be a nonnegative number of seconds or Inf.", call. = FALSE)
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1L || !is.finite(epsilon) || epsilon < 0) {
    stop("`epsilon` must be a finite nonnegative number.", call. = FALSE)
  }
  if (!is.list(fit) || !identical(fit$engine, "sdp") ||
      !identical(fit$objective_type, "squared") || !is.null(fit$rho_values)) {
    stop("Supply a fixed-calibration, squared-objective SDP fit.", call. = FALSE)
  }
  search <- if (is.null(fit$search_result)) fit else fit$search_result
  saved_xi <- fit$xi
  if (is.null(saved_xi) && length(search$sdp_solutions)) {
    saved_xi <- search$sdp_solutions[[1L]]$xi
  }
  if (is.null(xi)) xi <- saved_xi
  if (is.null(xi)) stop("Supply `xi` for this search result.", call. = FALSE)
  xi <- validate_xi(xi)
  if (!is.null(saved_xi) && xi != saved_xi) stop("`xi` differs from the fit.", call. = FALSE)
  gamma_bar <- validate_gamma_bar(fit$gamma_bar)
  W <- validate_adjacency_matrix(W, binary = TRUE)
  graph <- refinement_graph(W)
  n <- graph$n
  grid <- search$k_grid
  if (!length(grid) || !is.numeric(grid) || any(!is.finite(grid)) ||
      any(grid != floor(grid) | grid < 1 | grid > n) || anyDuplicated(grid) ||
      length(search$solutions) != length(grid) || !is_valid_cluster_vector(fit$clusters, n)) {
    stop("The fit's clustering and K grid must match the dimensions of W.", call. = FALSE)
  }
  fitted_risk <- refinement_risk(graph, canonicalize_clusters(fit$clusters), xi)
  if (!isTRUE(all.equal(fitted_risk, unname(fit$objective), tolerance = 1e-8))) {
    stop("The supplied W and xi do not reproduce the fitted partition's risk.", call. = FALSE)
  }
  grid <- as.integer(grid)
  if (isTRUE(fit$include_bernoulli) && !(n %in% grid)) grid <- c(grid, n)
  # Compare at the integer threshold. For example, 1.4 * 45 / 3 rounds below 21.
  nearest <- round(pmin(n, gamma_bar * n / grid))
  cap <- nearest - (nearest * grid / n > gamma_bar)
  tab <- data.frame(
    k = grid, cap = cap, start_source = NA_character_,
    initial_objective = Inf, upper_bound = Inf, analytic_bound = xi / grid,
    sdp_reported_objective = NA_real_, sdp_bound = NA_real_, lower_bound = xi / grid,
    solver_status = "NOT_RUN",
    gurobi_objval = NA_real_, gurobi_objbound = NA_real_, gurobi_mipgap = NA_real_,
    runtime = NA_real_, nodecount = NA_real_, message = NA_character_
  )
  labels <- vector("list", length(grid))
  shared_bound <- NULL
  for (i in seq_along(grid)) {
    k <- grid[i]
    if (length(search$sdp_lower_bounds) >= i) {
      tab$sdp_reported_objective[i] <- search$sdp_lower_bounds[i]
    }
    if (k * tab$cap[i] < n) {
      tab$solver_status[i] <- "INFEASIBLE_CAP"
      tab$lower_bound[i] <- Inf
      next
    }
    if (k == 1L || k == n) {
      initial <- list(labels = if (k == 1L) rep(1L, n) else seq_len(n), source = "unique_partition")
    } else {
      sol <- search$solutions[[i]]
      candidates <- c(list(sol$clusters), sol$candidates)
      if (fit$selected_k == k) candidates <- c(list(fit$clusters), candidates)
      initial <- refinement_start(graph, k, tab$cap[i], candidates, xi)
    }
    labels[[i]] <- initial$labels
    tab$start_source[i] <- initial$source
    tab$upper_bound[i] <- tab$initial_objective[i] <- refinement_risk(graph, labels[[i]], xi)
    if (initial$source == "unique_partition") {
      tab$solver_status[i] <- "ANALYTIC"
      tab$lower_bound[i] <- tab$upper_bound[i]
    } else if (length(search$sdp_solutions) >= i && elapsed() < time_limit) {
      raw <- search$sdp_solutions[[i]]
      shared <- !isTRUE(fit$k_constraint) && !isTRUE(raw$k_constraint)
      if (!shared || is.null(shared_bound)) {
        bound <- refinement_sdp_bound(raw, graph, xi, k, gamma_bar)
        if (shared && is.finite(bound)) shared_bound <- bound
      } else {
        bound <- shared_bound
      }
      if (is.finite(bound) && bound <= tab$upper_bound[i]) {
        tab$sdp_bound[i] <- bound
        tab$lower_bound[i] <- max(tab$lower_bound[i], bound)
      }
    }
    # The analytic bound and an attained balanced risk can differ by a few ulps.
    tab$lower_bound[i] <- min(tab$lower_bound[i], tab$upper_bound[i])
  }

  tab$initial_lower_bound <- tab$lower_bound
  feasible <- is.finite(tab$upper_bound)
  solve_model <- NULL
  reason <- if (any(feasible)) "solver_finished" else "infeasible"
  for (i in order(tab$lower_bound)) {
    if (!feasible[i] || tab$solver_status[i] == "ANALYTIC") next
    upper <- min(tab$upper_bound)
    if (refinement_gap(upper, tab$lower_bound[i]) <= epsilon) {
      tab$solver_status[i] <- "BOUND_SUFFICIENT"
      next
    }
    if (elapsed() >= time_limit) {
      reason <- "time_limit"
      break
    }
    k <- grid[i]
    result <- tryCatch({
      model <- refinement_model(graph, k, tab$cap[i], xi, labels[[i]])
      if (is.null(solve_model)) solve_model <- refinement_solver(backend)
      remaining <- time_limit - elapsed()
      if (remaining <= 0) {
        list(status = "TIME_LIMIT")
      } else {
        params <- list(OutputFlag = 0L, MIPGap = epsilon / (1 + epsilon), MIPGapAbs = 0,
                       BestBdStop = upper / (1 + epsilon))
        if (is.finite(remaining)) params$TimeLimit <- remaining
        solve_model(model, params)
      }
    }, error = function(e) list(status = "ERROR", message = conditionMessage(e)))
    tab$solver_status[i] <- result$status
    for (field in c("objval", "objbound", "mipgap", "runtime", "nodecount")) {
      value <- result[[field]]
      if (length(value) == 1L) {
        column <- if (field %in% c("runtime", "nodecount")) field else paste0("gurobi_", field)
        tab[[column]][i] <- as.numeric(value)
      }
    }
    if (result$status == "ERROR") {
      tab$message[i] <- result$message
      reason <- "solver_error"
      break
    }
    if (result$status %in% c("INFEASIBLE", "UNBOUNDED", "INF_OR_UNBD", "NUMERIC")) {
      tab$message[i] <- "Gurobi could not establish bounds for this bounded model with a verified start."
      reason <- "solver_error"
      break
    }
    if (!is.null(result$x)) {
      assignment <- matrix(result$x[seq_len(n * k)], n, k)
      if (all(is.finite(assignment)) && all(rowSums(assignment > 0.5) == 1L)) {
        candidate <- canonicalize_clusters(max.col(assignment, ties.method = "first"))
        sizes <- tabulate(candidate, k)
        if (all(sizes >= 1L & sizes <= tab$cap[i])) {
          risk <- refinement_risk(graph, candidate, xi)
          if (risk < tab$upper_bound[i]) {
            labels[[i]] <- candidate
            tab$upper_bound[i] <- risk
            if (risk < tab$lower_bound[i]) {
              tab$lower_bound[i] <- min(risk, tab$analytic_bound[i])
            }
          }
        }
      }
    }
    bound <- tab$gurobi_objbound[i]
    if (is.finite(bound) && abs(bound) < 1e100) {
      # Permit rounding at an attained incumbent; reject material inconsistencies.
      if (bound > tab$upper_bound[i] + 1e-7 * max(1, abs(tab$upper_bound[i]))) {
        tab$message[i] <- "Gurobi's bound exceeds a verified feasible incumbent."
        reason <- "solver_error"
        break
      }
      tab$lower_bound[i] <- max(tab$lower_bound[i], min(bound, tab$upper_bound[i]))
    }
    if (result$status == "TIME_LIMIT") {
      reason <- "time_limit"
      break
    }
  }
  names(labels) <- paste0("k_", grid)
  best <- if (any(feasible)) which.min(tab$upper_bound) else NA_integer_
  upper <- tab$upper_bound[best]
  lower <- if (any(feasible)) min(tab$lower_bound) else NA_real_
  achieved <- if (any(feasible)) refinement_gap(upper, lower) else NA_real_
  target_met <- !is.na(achieved) && achieved <= epsilon
  if (target_met) reason <- "target_reached"
  initial_upper <- if (any(feasible)) min(tab$initial_objective) else NA_real_
  initial_lower <- if (any(feasible)) min(tab$initial_lower_bound) else NA_real_
  list(clusters = if (any(feasible)) labels[[best]] else NULL, selected_k = grid[best],
       objective = upper, upper_bound = upper, lower_bound = lower, epsilon = achieved,
       Gamma_n = 1 + achieved, absolute_gap = max(0, upper - lower),
       requested_epsilon = epsilon, target_met = target_met, stop_reason = reason,
       initial_objective = initial_upper, initial_lower_bound = initial_lower,
       initial_epsilon = if (any(feasible)) refinement_gap(initial_upper, initial_lower) else NA_real_,
       gurobi_mipgap = tab$gurobi_mipgap[best], elapsed = elapsed(), time_limit = time_limit,
       xi = xi, gamma_bar = gamma_bar, backend = backend, per_k = tab, partitions = labels)
}
