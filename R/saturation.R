# Grid approximation to the alternative design rule in Appendix C.3.

validate_saturation_parameters <- function(rho, p) {
  scalar <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
  if (!scalar(rho) || rho < 0 || rho > 1) {
    stop("Saturation requires a finite scalar `rho` in [0, 1].", call. = FALSE)
  }
  if (!scalar(p) || p <= 0 || p >= 1) {
    stop("Saturation requires a finite scalar `p` strictly between 0 and 1.", call. = FALSE)
  }
}

saturation_grid_fit <- function(W, target, source_grid, rho, p, fixed_call, keep_fits) {
  n <- nrow(W)
  if (n == 0L) stop("Saturation requires at least one unit.", call. = FALSE)
  grid <- sort(unique(validate_nonnegative_grid(source_grid, "xi_grid")))
  h <- mean(rowSums(W) > 0)
  scale <- 4 * p * (1 - p)
  xi_p <- target / scale
  if (any(!is.finite(xi_p))) stop("The adjusted weight xi / (4*p*(1-p)) exceeds the numeric range.", call. = FALSE)

  fits <- lapply(grid, function(weight) {
    fit <- fixed_call(xi_value = weight)
    if (keep_fits) return(fit)
    fit[c("clusters", "components", "selected_k", "selected_method")]
  })
  names(fits) <- as.character(grid)
  b <- vapply(fits, function(fit) fit$components$bias, numeric(1L), USE.NAMES = FALSE)
  q <- vapply(fits, function(fit) fit$components$variance, numeric(1L), USE.NAMES = FALSE)
  candidates <- data.frame(
    source_xi = grid, ordinary_bias = b, sum_squared_shares = q,
    K = vapply(fits, function(fit) fit$selected_k, integer(1L), USE.NAMES = FALSE),
    method = vapply(fits, function(fit) fit$selected_method, character(1L), USE.NAMES = FALSE)
  )
  bias <- rho * b + (1 - rho) * h
  size_term <- rho * q + (1 - rho) / n
  variance <- size_term / scale
  if (any(!is.finite(variance))) stop("The saturation variance exceeds the numeric range.", call. = FALSE)

  select_target <- function(j) {
    weighted_variance <- xi_p[j] * size_term
    loss <- bias^2 + weighted_variance
    # Remove common constants and the common factor rho before ranking.
    # This also avoids cancellation when rho is close to zero.
    score <- xi_p[j] * q + b * (rho * b + 2 * (1 - rho) * h)
    best <- if (rho == 0) 1L else order(score, b, q, grid)[1L]
    tilde <- NA_real_
    if (rho == 0) {
      idx <- 1L
      rule <- "independent_assignment"
    } else if (rho < 1 && b[best] == 0) {
      zero <- which(b == 0)
      idx <- zero[order(q[zero], grid[zero])[1L]]
      if (h > 0) tilde <- 0
      rule <- "minimum_size_term_at_zero_bias"
    } else {
      tilde <- if (rho == 1) xi_p[j] else xi_p[j] * (b[best] / bias[best])
      distance <- abs(grid - tilde)
      nearest <- min(distance)
      # Allow a few rounding units at an arithmetic midpoint.
      near <- which(distance - nearest <= 4 * .Machine$double.eps * nearest)
      idx <- near[order(score[near], grid[near])[1L]]
      rule <- "nearest_weight"
    }
    data.frame(
      index = idx, xi = target[j], xi_p = xi_p[j], xi_tilde = tilde,
      source_xi = grid[idx], K = candidates$K[idx], method = candidates$method[idx],
      ordinary_bias = b[idx], sum_squared_shares = q[idx],
      bias = bias[idx], squared_bias = bias[idx]^2, variance = variance[idx],
      weighted_variance = weighted_variance[idx], objective = loss[idx],
      grid_min_xi = grid[best], grid_min_bias = b[best],
      grid_min_objective = loss[best], selection_rule = rule
    )
  }

  selected <- do.call(rbind, lapply(seq_along(target), select_target))
  chosen <- fits[selected$index]
  selected$index <- NULL
  labels <- lapply(chosen, function(fit) fit$clusters)
  sizes <- lapply(chosen, function(fit) fit$components$cluster_sizes)
  if (length(target) == 1L) {
    clusters <- labels[[1L]]
    sizes <- sizes[[1L]]
  } else {
    clusters <- do.call(cbind, labels)
    dimnames(clusters) <- list(rownames(W), as.character(target))
    names(sizes) <- as.character(target)
  }
  out <- list(
    algorithm = "saturation_grid", design = "saturation", estimator = "IPW",
    xi = target, xi_grid = grid, rho = rho, p = p, h_n = h, clusters = clusters,
    selected_k = selected$K, selected_method = selected$method,
    objective = selected$objective,
    components = list(bias = selected$bias, variance = selected$variance,
                      num_clusters = selected$K, cluster_sizes = sizes),
    selected = selected, candidates = candidates
  )
  if (keep_fits) out$source_fits <- fits
  out
}
