library(CausalClustering)

same <- function(x, y) {
  stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-12)))
}
fails <- function(expr, message) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(message, conditionMessage(error), fixed = TRUE))
}

# Calculate b and q directly from labels, independently of the package loss.
ordinary_parts <- function(W, z) {
  degree <- rowSums(W)
  external <- rowSums(W * outer(z, z, "!="))
  c(b = mean(external / pmax(degree, 1)), q = sum((table(z) / length(z))^2))
}
W <- matrix(0, 7L, 7L)
W[cbind(c(1, 1, 2, 3, 4, 4, 5), c(2, 3, 3, 4, 5, 6, 6))] <- 1
W <- W + t(W)
dimnames(W) <- list(letters[1:7], letters[1:7])
args <- list(W = W, methods = "hierarchical", seed = 3, engine = "spectral",
             min_k = 2L, max_k = 4L)
ordinary <- function(x, args) do.call(causal_clustering_algorithm, c(args, list(xi = x)))
sat <- function(args, ...) do.call(causal_clustering_algorithm, c(args, list(design = "saturation", ...)))
grid <- c(0.1, 0.35, 1, 2)
target <- c(2, 0, 1, 2, 0.1)
p <- 0.4
rho <- 0.6
h <- 6 / 7
scale <- 4 * p * (1 - p)
fits <- lapply(grid, ordinary, args = args)
parts <- vapply(fits, function(f) ordinary_parts(W, f$clusters), c(b = 0, q = 0))
b <- parts["b", ]
q <- parts["q", ]
out <- sat(args, p = p, rho = rho, xi = target, xi_grid = c(2, grid[2:1], 1, 2))
stopifnot(identical(out$xi, target), identical(out$xi_grid, grid), is.null(out$source_fits),
          identical(dimnames(out$clusters), list(rownames(W), as.character(target))))
same(out$h_n, h)
same(out$candidates$ordinary_bias, b)
same(out$candidates$sum_squared_shares, q)
for (j in seq_along(target)) {
  xi_p <- target[j] / scale
  bias <- rho * b + (1 - rho) * h
  v <- (rho * q + (1 - rho) / nrow(W)) / scale
  loss <- bias^2 + target[j] * v
  best <- order(loss, b, q, grid)[1L]
  tilde <- xi_p * b[best] / bias[best]
  i <- order(abs(grid - tilde), loss, grid)[1L]
  row <- out$selected[j, ]
  same(row$xi_tilde, tilde)
  same(row$source_xi, grid[i])
  same(row$grid_min_xi, grid[best])
  same(row$grid_min_objective, min(loss))
  same(row$squared_bias, bias[i]^2)
  same(row$weighted_variance, target[j] * v[i])
  same(out$objective[j], loss[i])
  same(out$components$variance[j], v[i])
  same(out$clusters[, j], fits[[i]]$clusters)
  same(out$components$cluster_sizes[[j]], fits[[i]]$components$cluster_sizes)
}
stopifnot(any(out$objective - out$selected$grid_min_objective > 1e-5))
same(out$objective, out$components$bias^2 + out$xi * out$components$variance)
same(sat(args, xi = target, xi_grid = grid, p = 1 - p, rho = rho)$objective, out$objective)

# Endpoints, scalar return shape, and ordinary versus saturation grid behavior.
independent <- sat(args, xi = target, xi_grid = grid, p = p, rho = 0)
same(independent$objective, h^2 + target / (scale * nrow(W)))
stopifnot(all(is.na(independent$selected$xi_tilde)), all(independent$selected$source_xi == min(grid)))
cluster <- sat(args, xi_grid = grid, p = 0.5, rho = 1)
same(cluster$objective, vapply(fits, function(f) f$objective, numeric(1L)))
for (i in seq_along(grid)) same(cluster$clusters[, i], fits[[i]]$clusters)
adjusted <- sat(args, xi = grid[2L] * scale, xi_grid = grid, p = p, rho = 1)
same(adjusted$clusters, fits[[2L]]$clusters)
same(adjusted$objective, fits[[2L]]$objective)
same(adjusted$selected$xi_tilde, grid[2L])
by_calibration <- sat(args, calibration_range = c(1, 0.5), xi_grid = grid, p = p, rho = rho)
same(by_calibration$objective, out$objective[c(3L, 1L)])

# Test the grid rule with known ordinary optima, including exact ties at xi=0.
grid_fit <- getFromNamespace("saturation_grid_fit", "CausalClustering")
oracle <- function(W, labels) {
  parts <- vapply(labels, function(z) ordinary_parts(W, z), c(b = 0, q = 0))
  function(xi_value) {
    i <- which.min(parts["b", ]^2 + xi_value * parts["q", ])
    z <- labels[[i]]
    list(clusters = z, components = list(bias = parts["b", i], variance = parts["q", i],
         cluster_sizes = as.integer(table(z))), selected_k = length(unique(z)),
         selected_method = "exact")
  }
}
pair <- matrix(c(0, 1, 1, 0), 2L, 2L)
pair_fit <- oracle(pair, list(c(1L, 1L), 1:2))
# Enumerate all 52 partitions of a four-node path plus an isolate. The
# effective weight for the global saturation optimum is exactly 5/12.
path <- matrix(0, 5, 5)
path[cbind(1:3, 2:4)] <- 1
path <- path + t(path)
all_labels <- list(1L)
for (node in 2:5) {
  all_labels <- do.call(c, lapply(all_labels, function(z) {
    lapply(seq_len(max(z) + 1L), function(k) c(z, k))
  }))
}
losses <- vapply(all_labels, function(z) {
  parts <- ordinary_parts(path, z)
  ((parts["b"] + 4/5) / 2)^2 + (parts["q"] + 1/5) / (2 * 4 * 0.4 * 0.6)
}, numeric(1L))
exact_path <- grid_fit(path, 1, c(0, 0.1, 5/12, 2), 0.5, 0.4, oracle(path, all_labels), FALSE)
stopifnot(length(losses) == 52L, exact_path$selected$ordinary_bias > 0)
same(exact_path$objective, min(losses))
same(exact_path$objective, 13/24)
same(exact_path$selected$xi_tilde, 5/12)
same(exact_path$selected$source_xi, 5/12)

# At an exact midpoint the higher weight wins if its returned design has lower
# saturation loss. If both losses tie, the smaller weight wins.
tie <- grid_fit(pair, 2.5, c(1, 4), 1, 0.5, pair_fit, FALSE)
same(tie$selected$source_xi, 4)
tie <- grid_fit(pair, 2, c(3, 1), 1, 0.5, pair_fit, FALSE)
same(tie$selected$source_xi, 1)
disjoint <- kronecker(diag(2), pair)
exact <- oracle(disjoint, list(rep(1L, 4), c(1L, 1L, 2L, 2L), 1:4))
calls <- numeric()
counted <- function(xi_value) {
  calls <<- c(calls, xi_value)
  exact(xi_value)
}
zero <- grid_fit(disjoint, c(0, 1), c(10, 0, 0.1, 10, 0), 0.5, 0.5, counted, FALSE)
same(calls, c(0, 0.1, 10))
stopifnot(all(zero$selected$source_xi == 0.1), all(zero$selected$xi_tilde == 0),
          all(zero$selected$ordinary_bias == 0), all(zero$selected$sum_squared_shares == 0.5))
same(zero$clusters[, 1], c(1, 1, 2, 2))
almost_independent <- grid_fit(disjoint, 1, c(0, 0.1, 10), 1e-18, 0.5, exact, FALSE)
same(almost_independent$selected$grid_min_xi, 0.1)
one <- sat(list(W = matrix(0, 1L, 1L), engine = "spectral"), xi_grid = c(2, 1),
           p = p, rho = rho)
stopifnot(identical(dim(one$clusters), c(1L, 2L)), one$h_n == 0,
          all(one$clusters == 1), all(is.na(one$selected$xi_tilde)))
same(one$objective, c(2, 1) / scale)

# Exercise the actual SDP, fixed K, caps, optional storage and both refinement
# choices. Compare against an independent call to the ordinary public API.
if (requireNamespace("sdpt3r", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
  sdp <- list(W = W, min_k = 3L, max_k = 3L, methods = "hierarchical",
              seed = 3, k_constraint = TRUE, gamma_bar = 2,
              box_constraints = FALSE, keep_sdp_solutions = TRUE)
  for (refine in c(TRUE, FALSE)) {
    sdp$refinement <- refine
    x <- sat(sdp, xi = 0.75, xi_grid = c(0.3, 1.2), p = 0.4, rho = 0.7)
    stopifnot(length(x$source_fits) == 2L, x$selected_k == 3L, is.null(x$Gamma_n))
    for (i in seq_along(x$xi_grid)) {
      f <- x$source_fits[[i]]
      plain <- ordinary(x$xi_grid[i], sdp)
      same(f$clusters, plain$clusters)
      stopifnot(identical(f$refinement, plain$refinement),
                length(f$search_result$sdp_solutions) > 0L, f$k_constraint, !f$box_constraints)
    }
    same(x$clusters, x$source_fits[[match(x$selected$source_xi, x$xi_grid)]]$clusters)
  }
}

# Validate parameters before solving and preserve ordinary dispatch.
for (bad in list(NULL, -0.1, 1.1, NA_real_, NaN, Inf, c(0, 1), "0.5")) {
  fails(sat(args, xi = 1, rho = bad, p = 0.5), "`rho`")
}
for (bad in list(NULL, 0, 1, -1, NaN, Inf, c(0.2, 0.5), matrix(0.5))) {
  fails(sat(args, xi = 1, rho = 0.5, p = bad), "`p`")
}
fails(sat(args, xi = 1, rho = 0.5, p = 0.5, estimator = "difference in means"), "IPW")
fails(sat(args, xi = 1, rho = 0.5, p = 0.5, partitions = 1:7), "partitions")
fails(sat(args, xi = 1, xi_grid = c(-1, 1), rho = 1, p = 0.5), "xi_grid")
fails(sat(args, xi = Inf, rho = 1, p = 0.5), "xi")
fails(sat(args, xi = 1, xi_grid = numeric(), rho = 1, p = 0.5), "xi_grid")
fails(sat(args, xi_range = 1:3, rho = 1, p = 0.5), "length two")
fails(sat(args, xi = 1, calibration = 1, xi_grid = 1:2, rho = 1, p = 0.5), "exactly one")
fails(causal_clustering_algorithm(W, xi = 1, rho = 1), "design = 'saturation'")
fails(causal_clustering_algorithm(W, xi_grid = grid, engine = "spectral"), "Algorithm 2")
stopifnot(identical(ordinary(1, args),
                    do.call(causal_clustering_algorithm, c(args, list(xi = 1, design = "cluster")))))
