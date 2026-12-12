# Exact maximum over cluster signs in Appendix C.5.1. For s <= n/2 the
# coefficient on the selected sum of squared sizes is nonnegative.
dm_variance <- function(sizes) {
  sizes <- as.double(sizes)
  n <- sum(sizes)
  half <- floor(n / 2)
  best <- rep(-Inf, half + 1)
  best[1L] <- 0
  # Binary bundles of equal sizes span all multiplicities, including zero.
  # The reward for r identical clusters is r*m^2, not (r*m)^2.
  counts <- tabulate(sizes)
  for (m in which(counts > 0)) {
    left <- counts[m]
    bundle <- 1
    while (left > 0) {
      take <- min(bundle, left)
      weight <- take * m
      if (weight <= half) {
        dest <- seq.int(weight + 1, half + 1)
        best[dest] <- pmax(best[dest], best[dest - weight] + take * as.double(m)^2)
      }
      left <- left - take
      bundle <- 2 * bundle
    }
  }
  feasible <- which(is.finite(best))
  share <- (feasible - 1) / n
  4 * max(share^2 * sum((sizes / n)^2) + (1 - 2*share) * (best[feasible] / n^2))
}

# Vertices of the epigraph t >= max(0, lower - source_xi*q), 0 <= q <= 1.
# Intersections of inactive lines are harmless. The endpoints of each K's
# feasible interval are added separately when solving its two-variable LP.
dm_envelope <- function(bounds) {
  slopes <- sort(unique(c(0, bounds$xi)))
  intercept <- vapply(slopes, function(x) max(c(0, bounds$lower_bound[bounds$xi == x])), 0.0)
  knots <- numeric()
  for (i in seq_along(slopes)[-1L]) {
    j <- seq_len(i - 1L)
    knots <- c(knots, (intercept[i] - intercept[j]) / (slopes[i] - slopes[j]))
  }
  knots <- unique(knots[is.finite(knots) & knots > 0 & knots < 1])
  at <- function(q) vapply(q, function(a) max(intercept - slopes * a), 0.0)
  list(q = knots, t = at(knots), at = at)
}

dm_path_bounds <- function(n, ks, xi, cap, bounds, candidates) {
  if (is.null(bounds)) bounds <- data.frame(xi = numeric(), lower_bound = numeric())
  if (!is.data.frame(bounds) || !all(c("xi", "lower_bound") %in% names(bounds)) ||
      !is.numeric(bounds$xi) || !is.numeric(bounds$lower_bound) ||
      any(!is.finite(bounds$xi) | bounds$xi <= 0) || any(!is.finite(bounds$lower_bound))) {
    stop("Supply finite IPW lower bounds with columns xi and lower_bound.", call. = FALSE)
  }
  if (!"K" %in% names(bounds) || (is.logical(bounds$K) && all(is.na(bounds$K)))) {
    bounds$K <- rep(NA_integer_, nrow(bounds))
  }
  if (!is.numeric(bounds$K) || any(!is.na(bounds$K) &
      (!is.finite(bounds$K) | bounds$K != floor(bounds$K) | bounds$K < 2 | bounds$K > n))) {
    stop("A bound's K must be missing (shared) or an integer from 2 to n.", call. = FALSE)
  }
  shared <- is.na(bounds$K)
  for (i in seq_len(nrow(bounds))) {
    use <- if (shared[i]) seq_len(nrow(candidates)) else which(candidates$K == bounds$K[i])
    if (length(use)) {
      feasible <- min(candidates$bias2[use] + bounds$xi[i] * candidates$q[use])
      if (bounds$lower_bound[i] > feasible + 1e-12 * max(1, feasible)) {
        stop("An IPW lower bound exceeds a feasible IPW loss at its source weight.", call. = FALSE)
      }
    }
  }
  common <- dm_envelope(bounds[shared, , drop = FALSE])
  L <- matrix(Inf, length(ks), length(xi))
  for (i in seq_along(ks)) {
    k <- ks[i]
    top <- min(n - k + 1, floor(cap * n / k))
    if (top * k < n) next
    m <- top / n
    eta <- max((1 - m)^2, 1 - 4*m^2)
    specific <- !shared & bounds$K == k
    env <- if (any(specific)) dm_envelope(bounds[shared | specific, , drop = FALSE]) else common
    inside <- env$q > 1/k & env$q < m
    q <- c(1/k, m, env$q[inside])
    t <- c(env$at(c(1/k, m)), env$t[inside])
    L[i, ] <- vapply(xi, function(x) min(t + x * (eta*q)), 0.0)
  }
  dimnames(L) <- list(ks, as.character(xi))
  L
}

# Generate one fixed-K local optimum and the ordinary move-and-merge result
# from the IPW winner at each (source xi, starting K).
dm_ipw_partitions <- function(W, grid, ks, k_constraint, gamma_bar, seed, methods, n_eig,
                              box_constraints, try_sign_flip, engine, refinement,
                              keep_search_matrices, keep_sdp_solutions) {
  out <- list()
  source_fits <- list()
  feasible <- if (k_constraint) ks[ks * floor(gamma_bar*nrow(W)/ks) >= nrow(W)] else ks
  for (x in grid) {
    round_range <- function(counts) {
      constrained_matrix <- k_constraint && keep_search_matrices
      fit <- causal_clustering_algorithm1(W, xi = x, min_k = min(counts), max_k = max(counts),
        engine = engine, seed = seed, methods = methods, n_eig = n_eig,
        k_constraint = k_constraint, gamma_bar = gamma_bar, box_constraints = box_constraints,
        try_sign_flip = try_sign_flip, refinement = FALSE,
        keep_search_matrices = keep_search_matrices,
        keep_sdp_solutions = keep_sdp_solutions || constrained_matrix)
      if (keep_search_matrices || keep_sdp_solutions) {
        if (constrained_matrix) {
          fit$search_result$search_matrix <- fit$search_result$sdp_solutions[[1L]]$X_matrix
          if (!keep_sdp_solutions) fit$search_result$sdp_solutions <- NULL
        }
        id <- paste0("xi_", sprintf("%.17g", x))
        if (k_constraint) id <- paste0(id, "_K_", counts)
        source_fits[[id]] <<- fit
      }
      fit$search_result$solutions
    }
    # A shared relaxation is solved once. K-specific SDPs only need feasible K.
    starts <- if (k_constraint) do.call(c, lapply(feasible, round_range)) else round_range(ks)
    for (s in starts) {
      k <- s$num_clusters
      if (is.null(s$clusters)) stop("No feasible IPW rounding at xi = ", x, ", K = ", k, ".")
      key <- paste0("xi_", sprintf("%.17g", x), "_K_", k)
      if (!refinement) {
        out[[paste0(key, "_rounded")]] <- s$clusters
        next
      }
      fixed <- refine_causal_clustering_greedy(W, s$clusters, x, k, k, k_constraint, gamma_bar)
      out[[paste0(key, "_fixed")]] <- fixed$clusters
      if (length(ks) > 1L && k > min(ks)) {
        free <- refine_causal_clustering_greedy(W, s$clusters, x, min(ks), max(ks),
                                                 k_constraint, gamma_bar)
        out[[paste0(key, "_free")]] <- free$clusters
      }
    }
  }
  list(partitions = out, source_fits = source_fits)
}

#' Causal clustering for the standardized difference in means
#'
#' Select a partition that minimizes the leading difference-in-means risk in
#' Appendix C.5.1 over a finite library of IPW designs. The normalized loss is
#' squared average external-neighbor share plus xi times the exact worst-case
#' variance factor for the two sample means. For cluster weights w, this
#' factor maximizes the sum of w-squared times squared centered signs. A
#' subset-sum recursion evaluates it using O(K n) time and O(n) working memory.
#'
#' @param W Adjacency matrix, as in \code{\link{causal_clustering_algorithm}}.
#' @param xi Positive target calibration or vector of target calibrations.
#' @param xi_grid Positive IPW source weights for Algorithm 1. Used only when
#'   generating partitions. Defaults to the target calibrations.
#' @param partitions Optional already-refined partitions in network row order.
#'   Supply a label vector, a matrix with one partition per column, or a list
#'   of label vectors. They are evaluated as supplied. Column or list names
#'   identify candidates. Exact ties select the first supplied candidate.
#' @param min_k,max_k Inclusive admissible range for candidate and certificate
#'   cluster counts. At least two clusters are required. By default the upper
#'   limit is half the network (at least two) for generation and n for reuse.
#' @param k_constraint Enforce the maximum cluster size in the final class
#'   and in the K-specific SDP. FALSE uses only the nonempty-cluster restriction.
#' @param gamma_bar With a size cap, each size is at most floor(gamma_bar*n/K).
#' @param lower_bounds Optional data frame of certified IPW lower bounds, on the
#'   unscaled R (not nR) scale, with columns xi and lower_bound. An optional
#'   integer K identifies K-specific bounds. A missing K indicates a bound
#'   valid at all K. Supply dual-feasible or otherwise proven bounds. Without
#'   bounds the certificate uses only nonnegative bias and the cluster-size
#'   restrictions. Approximate primal SDP values are never used as dual bounds.
#' @param seed,methods,n_eig,box_constraints,try_sign_flip Rounding and SDP
#'   options passed to \code{\link{causal_clustering_algorithm1}} for generation.
#' @param engine Algorithm 1 engine for generating candidates. Defaults to the SDP.
#' @param refinement Apply the fixed-K and move-and-merge IPW refinements to
#'   generated candidates. With FALSE, score the IPW rounding at each starting K.
#'   Supplied partitions are always scored as given.
#' @param include_bernoulli Also admit the all-singleton design and include
#'   its cluster count in the certificate, even when it exceeds max_k.
#' @param keep_search_matrices,keep_sdp_solutions Retain the corresponding
#'   Algorithm 1 diagnostics in source_fits when generating candidates.
#' @details By default, for every source weight and feasible starting K, the Algorithm 1 IPW
#'   rounding is refined using the IPW objective at that source weight. The library
#'   includes both a fixed-K refinement and the usual refinement allowing mergers
#'   within the admissible range. Every target is minimized over the full library.
#'   The sign maximization and finite-library search are exact. The approximation
#'   ratio compares the selected loss with a valid lower bound over the full
#'   admissible partition class, including K values absent from a supplied library.
#' @return A list containing clusters (one column per target), selected (the
#'   winning candidate, its K, bias, squared bias, variance, weighted variance,
#'   loss, lower bound and Gamma for each target), candidates (components for
#'   every input design, including the IPW size factor q), and lower_by_k.
#'   Gamma is missing if a positive lower bound underflows in floating point.
#' @export
causal_clustering_difference_in_means <- function(W, xi, xi_grid = xi, partitions = NULL,
    min_k = 2L, max_k = if (is.null(partitions)) max(2L, floor(nrow(W)/2)) else nrow(W),
    k_constraint = FALSE, gamma_bar = 10, lower_bounds = NULL, seed = NULL,
    methods = available_discretization_methods(), n_eig = NULL, box_constraints = TRUE,
    try_sign_flip = TRUE, refinement = TRUE, engine = c("sdp", "spectral"),
    include_bernoulli = FALSE, keep_search_matrices = FALSE, keep_sdp_solutions = FALSE) {
  W <- validate_adjacency_matrix(W)
  n <- nrow(W)
  xi <- validate_positive_grid(xi, "xi")
  refinement <- validate_refinement(refinement)
  engine <- match.arg(engine)
  if (n < 2L || length(min_k) != 1L || length(max_k) != 1L ||
      !is.numeric(min_k) || !is.numeric(max_k) || any(!is.finite(c(min_k, max_k))) ||
      any(c(min_k, max_k) != floor(c(min_k, max_k))) ||
      min_k < 2L || max_k > n || min_k > max_k) {
    stop("Require integer bounds 2 <= min_k <= max_k <= n.", call. = FALSE)
  }
  if (!is.logical(k_constraint) || length(k_constraint) != 1L || is.na(k_constraint)) {
    stop("k_constraint must be TRUE or FALSE.", call. = FALSE)
  }
  ks <- seq.int(min_k, max_k)
  gamma_bar <- validate_gamma_bar(gamma_bar)
  cap <- if (k_constraint) gamma_bar else Inf
  if (is.null(partitions)) {
    grid <- unique(validate_positive_grid(xi_grid, "xi_grid"))
    generated <- dm_ipw_partitions(W, grid, ks, k_constraint, gamma_bar, seed, methods,
                                   n_eig, box_constraints, try_sign_flip, engine, refinement,
                                   keep_search_matrices, keep_sdp_solutions)
    partitions <- generated$partitions
    if (!length(partitions) && !include_bernoulli) {
      stop("No K in the requested range admits the cluster-size cap.", call. = FALSE)
    }
  } else if (keep_search_matrices || keep_sdp_solutions) {
    stop("Solver diagnostics require generating candidates from W.", call. = FALSE)
  }
  if (is.matrix(partitions)) {
    mat <- partitions
    partitions <- lapply(seq_len(ncol(mat)), function(j) mat[, j])
    names(partitions) <- colnames(mat)
  } else if (is.atomic(partitions) && is.null(dim(partitions))) {
    partitions <- list(partitions)
  }
  if (!is.list(partitions)) stop("Supply a label vector, a matrix, or a list of partitions.")
  if (include_bernoulli) {
    partitions <- c(partitions, list(bernoulli = seq_len(n)))
    ks <- sort(unique(c(ks, n)))
  }
  if (!length(partitions)) stop("Supply at least one partition.")
  ids <- names(partitions)
  if (is.null(ids)) ids <- rep("", length(partitions))
  blank <- is.na(ids) | ids == ""
  ids[blank] <- paste0("partition_", which(blank))
  ids <- make.unique(ids)
  edge <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  degree <- rowSums(W)
  weight <- 1/degree[edge[,1L]] + 1/degree[edge[,2L]]
  cache <- new.env(hash = TRUE, parent = emptyenv())
  score <- function(z) {
    if (!is.atomic(z) || !is.null(dim(z)) || length(z) != n || anyNA(z)) {
      stop("Each partition must have one nonmissing label per network row.", call. = FALSE)
    }
    z <- canonicalize_clusters(z)
    sizes <- tabulate(z)
    k <- length(sizes)
    if (!(k %in% ks) || max(sizes) > floor(cap*n/k)) {
      stop("A supplied partition violates the admissible K range or size cap.", call. = FALSE)
    }
    cut <- z[edge[,1L]] != z[edge[,2L]]
    key <- paste(sort.int(sizes), collapse = ",")
    variance <- cache[[key]]
    if (is.null(variance)) {
      variance <- dm_variance(sizes)
      cache[[key]] <- variance
    }
    c(K = k, bias = sum(weight[cut])/n, q = sum((sizes/n)^2), variance = variance)
  }
  values <- t(vapply(partitions, score, c(K = 0, bias = 0, q = 0, variance = 0)))
  candidates <- data.frame(candidate = ids, values, row.names = NULL)
  candidates$bias2 <- candidates$bias^2
  winners <- vapply(xi, function(x) which.min(candidates$bias2 + x*candidates$variance), 1L)
  selected <- candidates[winners, , drop = FALSE]
  rownames(selected) <- NULL
  selected$xi <- xi
  selected$weighted_variance <- xi * selected$variance
  selected$objective <- selected$bias2 + selected$weighted_variance
  lower <- dm_path_bounds(n, ks, xi, cap, lower_bounds, candidates)
  selected$lower_bound <- apply(lower, 2L, min)
  if (any(selected$lower_bound > selected$objective + 1e-12 * pmax(1,selected$objective))) {
    stop("The supplied lower bounds contradict a feasible candidate objective.", call. = FALSE)
  }
  selected$lower_bound <- pmin(selected$objective, selected$lower_bound)
  selected$Gamma <- ifelse(selected$lower_bound > 0, selected$objective / selected$lower_bound, NA_real_)
  clusters <- vapply(winners, function(j) canonicalize_clusters(partitions[[j]]), integer(n))
  dimnames(clusters) <- list(rownames(W), as.character(xi))
  fit <- list(clusters = clusters, selected = selected, candidates = candidates, lower_by_k = lower)
  if (keep_search_matrices || keep_sdp_solutions) fit$source_fits <- generated$source_fits
  fit
}
