library(CausalClustering)

# Independent oracle for small graphs. Keep one labelling per partition.
partitions <- function(n, k) {
  result <- list()
  visit <- function(prefix, used) {
    if (length(prefix) == n) {
      if (used == k) result[[length(result) + 1L]] <<- prefix
    } else {
      for (g in seq_len(min(k, used + 1L))) visit(c(prefix, g), max(used, g))
    }
  }
  visit(1L, 1L)
  result
}

oracle <- function(W, k, xi, cap) {
  candidates <- Filter(function(x) max(tabulate(x)) <= cap, partitions(nrow(W), k))
  if (!length(candidates)) return(Inf)
  min(vapply(candidates, function(x) compute_causal_clustering_objective(W, xi, x), numeric(1)))
}

# Make stored fits with controlled starts for failure/timeout tests.
stored_fit <- function(W, starts, xi = 1, gamma_bar = 10, bernoulli = FALSE) {
  grid <- as.integer(names(starts))
  scores <- vapply(starts, function(x) compute_causal_clustering_objective(W, xi, x), numeric(1))
  best <- which.min(scores)
  list(engine = "sdp", objective_type = "squared", xi = xi, gamma_bar = gamma_bar,
       include_bernoulli = bernoulli, k_constraint = FALSE,
       objective = unname(scores[best]), clusters = starts[[best]], selected_k = grid[best],
       search_result = list(k_grid = grid, solutions = lapply(starts, function(x) list(clusters = x))))
}

near <- function(x, y, tol = 1e-7) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol))
refine <- refine_causal_clustering_gurobi
d <- abs(outer(1:6, 1:6, "-"))
cycle6 <- 1 * (d == 1 | d == 5)
path6 <- 1 * (d == 1)
starts <- list("2" = c(1, 2, 1, 2, 1, 2), "3" = c(1, 2, 3, 1, 2, 3))
fit <- stored_fit(path6, starts)

if (requireNamespace("Matrix", quietly = TRUE)) {
  # Check the matrix actually handed to Gurobi, including the quadratic convention.
  irregular <- path6
  irregular[6, ] <- irregular[, 6] <- 0
  graph <- CausalClustering:::refinement_graph(irregular)
  caps <- c(4, 3)
  for (k in 2:3) {
    cap <- caps[k - 1L]
    for (labels in Filter(function(x) max(tabulate(x)) <= cap, partitions(6, k))) {
      model <- CausalClustering:::refinement_model(graph, k, cap, 0.8, labels)
      x <- model$start
      lhs <- as.numeric(model$A %*% x)
      eq <- model$sense == "="
      stopifnot(all(abs(lhs[eq] - model$rhs[eq]) < 1e-9),
                all(lhs[!eq] <= model$rhs[!eq] + 1e-9),
                all(x >= model$lb), all(x <= model$ub),
                near(sum(x * as.numeric(model$Q %*% x)), compute_causal_clustering_objective(irregular, 0.8, labels)))
    }
  }
}

timed <- refine(path6, fit, time_limit = 0, epsilon = 0)
stopifnot(timed$stop_reason == "time_limit", all(timed$per_k$solver_status == "NOT_RUN"),
          near(timed$objective, fit$objective), near(timed$lower_bound, 1/3))

bad_start <- stored_fit(path6, list("2" = c(7, 7, 7, 7, 7, 9)), gamma_bar = 1)
repaired <- refine(path6, bad_start, 0)
stopifnot(repaired$per_k$start_source == "repaired_sdp_rounding", max(table(repaired$clusters)) == 3)
bad_start$search_result$solutions[[1]]$candidates <- list(c(2, 2, 2, 1, 1, 1))
stopifnot(refine(path6, bad_start, 0)$per_k$start_source == "sdp_rounding")
missing <- fit
missing$search_result$solutions[[2]] <- list(error = "No rounding available")
missing$selected_k <- 2L
missing$clusters <- starts[[1]]
missing$objective <- compute_causal_clustering_objective(path6, 1, missing$clusters)
stopifnot(refine(path6, missing, 0)$per_k$start_source[2] == "balanced")

five <- path6[1:5, 1:5]
impossible <- stored_fit(five, list("2" = c(1, 1, 1, 2, 2)), gamma_bar = 1)
no_fit <- refine(five, impossible, 1)
stopifnot(no_fit$stop_reason == "infeasible", is.null(no_fit$clusters), is.na(no_fit$epsilon))
impossible$include_bernoulli <- TRUE
singleton <- refine(five, impossible, 0)
stopifnot(singleton$selected_k == 5L, singleton$epsilon == 0, singleton$target_met)

# An exactly integral cap and the immediately smaller representable gamma differ.
empty45 <- matrix(0, 45, 45)
boundary <- stored_fit(empty45, list("3" = rep(1:3, c(21, 12, 12))), gamma_bar = 1.4)
at_cap <- refine(empty45, boundary, 0)
boundary$gamma_bar <- 1.4 - .Machine$double.eps
below_cap <- refine(empty45, boundary, 0)
stopifnot(at_cap$per_k$cap == 21, at_cap$per_k$start_source == "sdp_rounding",
          below_cap$per_k$cap == 20, max(table(below_cap$clusters)) <= 20)

empty <- matrix(0, 6, 6)
zero <- refine(empty, stored_fit(empty, starts, xi = 0), 0)
stopifnot(zero$objective == 0, zero$epsilon == 0, zero$Gamma_n == 1)
positive <- refine(path6, stored_fit(path6, starts, xi = 0), 0)
stopifnot(positive$objective > 0, positive$lower_bound == 0, is.infinite(positive$epsilon))
trivial <- refine(path6, stored_fit(path6, list("1" = rep(1, 6))), 0)
stopifnot(trivial$epsilon == 0, trivial$per_k$solver_status == "ANALYTIC")
stopifnot(inherits(try(refine(path6, fit, -1), silent = TRUE), "try-error"),
          inherits(try(refine(path6, fit, 1, epsilon = -0.01), silent = TRUE), "try-error"),
          inherits(try(refine(path6, fit, 1, xi = 2), silent = TRUE), "try-error"),
          inherits(try(refine(empty, fit, 1), silent = TRUE), "try-error"),
          inherits(try(refine(path6, utils::modifyList(fit, list(engine = "spectral")), 1), silent = TRUE), "try-error"),
          inherits(try(refine(path6, utils::modifyList(fit, list(rho_values = 1)), 1), silent = TRUE), "try-error"))

if (requireNamespace("Matrix", quietly = TRUE)) {
  # Isolate the solver response to make a no-incumbent timeout deterministic.
  # K=3 is visited first; K=2 must still enter the global lower bound.
  run_with <- function(reply) {
    local_refine <- refine
    env <- new.env(parent = environment(refine))
    env$refinement_solver <- function(backend) function(model, params) reply
    environment(local_refine) <- env
    local_refine(cycle6, stored_fit(cycle6, starts), 30, epsilon = 0)
  }
  stopped <- run_with(list(status = "TIME_LIMIT", objbound = 0.55, runtime = 0.1, nodecount = 1))
  stopifnot(stopped$stop_reason == "time_limit", near(stopped$lower_bound, 0.5),
            near(stopped$upper_bound, fit$objective), is.na(stopped$per_k$gurobi_objval[2]),
            stopped$per_k$solver_status[1] == "NOT_RUN")
  failed <- run_with(list(status = "ERROR", message = "test solver unavailable"))
  stopifnot(failed$stop_reason == "solver_error", near(failed$objective, fit$objective))
}

# Opt in to actual solver integration with a licensed R or Python interface.
backend <- Sys.getenv("CAUSAL_CLUSTERING_TEST_GUROBI")
if (backend %in% c("R", "python")) {
  for (W in list(path6, cycle6, irregular)) {
    fixed <- stored_fit(W, starts, gamma_bar = 1.5)
    result <- refine(W, fixed, 30, epsilon = 0, backend = backend)
    exact <- vapply(2:3, function(k) oracle(W, k, 1, floor(1.5 * nrow(W)/k)), numeric(1))
    stopifnot(near(result$objective, min(exact)), near(result$lower_bound, min(exact)),
              result$objective < result$initial_objective, result$epsilon < 1e-7,
              result$stop_reason != "solver_error", all(result$per_k$lower_bound <= exact + 1e-7),
              any(is.finite(result$per_k$gurobi_objval)))
  }
  only_balance <- stored_fit(empty, list("2" = c(1, 1, 1, 1, 1, 2)))
  balanced <- refine(empty, only_balance, 30, epsilon = 0, backend = backend)
  stopifnot(near(balanced$objective, 0.5), near(balanced$lower_bound, 0.5))
  only_cut <- stored_fit(path6, starts, xi = 0, gamma_bar = 1)
  cut <- refine(path6, only_cut, 30, epsilon = 0, backend = backend)
  truth <- min(oracle(path6, 2, 0, 3), oracle(path6, 3, 0, 2))
  stopifnot(near(cut$objective, truth), near(cut$lower_bound, truth))

  if (requireNamespace("sdpt3r", quietly = TRUE)) {
    for (size in c(FALSE, TRUE)) {
      for (box in c(FALSE, TRUE)) {
        sdp <- causal_clustering_algorithm(cycle6, xi = 1, min_k = 2, max_k = 3, seed = 1,
              k_constraint = size, box_constraints = box, keep_sdp_solutions = TRUE)
        # A stored primal objective cannot certify optimality.
        sdp$search_result$sdp_lower_bounds[] <- 99
        result <- refine(cycle6, sdp, 30, epsilon = 1e-8, backend = backend)
        stopifnot(near(result$objective, 7/12), result$target_met,
                  all(result$per_k$sdp_reported_objective == 99),
                  all(is.finite(result$per_k$sdp_bound)),
                  all(result$per_k$sdp_bound <= c(11/18, 7/12) + 1e-7))
      }
    }
    seven <- matrix(0, 7, 7)
    seven[cbind(c(1, 2, 2, 3, 3, 3, 4, 5, 6), c(7, 5, 7, 4, 5, 6, 5, 6, 7))] <- 1
    seven <- seven + t(seven)
    sdp <- causal_clustering_algorithm(seven, xi = 0.8, min_k = 2, max_k = 3,
                                       methods = "kmeans", seed = 1, box_constraints = FALSE)
    direct <- sdp$search_result
    stopifnot(inherits(try(refine(seven, direct, 0), silent = TRUE), "try-error"),
              near(refine(seven, direct, 0, xi = 0.8)$objective, sdp$objective))
    result <- refine(seven, sdp, 30, epsilon = 0, backend = backend)
    exact <- min(oracle(seven, 2, 0.8, 7), oracle(seven, 3, 0.8, 7))
    stopifnot(result$selected_k == 3L, near(result$initial_objective, sdp$objective),
              near(result$objective, exact), near(result$lower_bound, exact))
  }
}
