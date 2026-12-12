# Rscript --vanilla tools/check-four-application-estimators.R ../five_applications [workers]
# Reproduce the published designs from the archived rounding and candidate libraries.
# All application inputs and reference results are read-only.
library(CausalClustering)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
root <- file.path(normalizePath(args[1L], mustWork = TRUE), "December2026")
workers <- if (length(args) == 2L) as.integer(args[2L]) else 1L
stopifnot(is.finite(workers), workers >= 1L)
ipw_dir <- file.path(root, "v4_greedy", "output")
dm_dir <- file.path(root, "v4_difference_in_means", "results")
pops <- readRDS(file.path(ipw_dir, "fit", "partitions.rds"))
libraries <- readRDS(file.path(dm_dir, "partitions.rds"))
reference <- read.csv(file.path(dm_dir, "by_population.csv"))
assignments <- read.csv(file.path(dm_dir, "assignments.csv.gz"))
ipw_path <- read.csv(file.path(ipw_dir, "empirical", "designs.csv"))
dm_path <- read.csv(file.path(dm_dir, "loss_path.csv"))

check_equal <- function(actual, expected, tolerance = 1e-9) {
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
            all(is.finite(expected)), all(abs(actual - expected) <= tolerance))
}

check_population <- function(g) {
  key <- paste(g$study, g$scope, sep = "/")
  candidates <- libraries[[key]]
  grid <- g$summary$xi
  ref <- reference[reference$study == g$study & reference$scope == g$scope, ]
  labels <- assignments[assignments$study == g$study & assignments$scope == g$scope, ]
  stopifnot(nrow(ref) == length(grid), identical(ref$xi, grid),
            identical(labels$index, seq_len(g$n)), !is.null(candidates))
  W <- matrix(0, g$n, g$n)
  W[g$e] <- 1
  W <- W + t(W)

  # The paper refines the rounded winner within each Chinese region and, in
  # the other studies, pools the component winners before the first greedy move.
  ipw <- lapply(seq_along(grid), function(j) {
    fit <- refine_causal_clustering_greedy(W, g$initial[, j], grid[j])
    stopifnot(identical(unname(fit$clusters), unname(g$labels[, j])))
    check_equal(g$n * fit$objective, g$summary$loss[j])
    check_equal(fit$components$bias, g$summary$bias[j])
    check_equal(fit$components$variance, g$summary$variance[j])
    c(K = fit$selected_k, loss = g$n * fit$objective)
  })
  ipw <- do.call(rbind, ipw)

  counts <- as.integer(rownames(candidates$lower_by_k))
  dm <- causal_clustering_algorithm(W, xi = grid, estimator = "difference in means",
      partitions = candidates$labels, min_k = min(counts), max_k = max(counts),
      lower_bounds = candidates$ipw_dual)
  expected_labels <- as.matrix(labels[sprintf("xi_%.2f", grid)])
  stopifnot(identical(unname(dm$clusters), unname(expected_labels)),
            identical(dm$selected$candidate, ref$dm_partition),
            identical(dm$lower_by_k, candidates$lower_by_k),
            nrow(dm$candidates) == unique(ref$distinct_candidates))
  check_equal(dm$selected_k, ref$dm_K, 0)
  check_equal(dm$components$bias, ref$dm_bias)
  check_equal(dm$components$variance, ref$dm_v)
  check_equal(g$n * dm$selected$bias2, ref$dm_bias_term)
  check_equal(g$n * dm$selected$weighted_variance, ref$dm_variance_term)
  check_equal(g$n * dm$objective, ref$dm_loss)
  check_equal(g$n * dm$selected$lower_bound, ref$dm_lower)
  check_equal(dm$Gamma_n, ref$dm_Gamma)
  data.frame(study = g$study, xi = grid, ipw_k = ipw[, "K"], ipw_loss = ipw[, "loss"],
             dm_k = dm$selected_k, dm_loss = g$n * dm$objective)
}

pieces <- parallel::mclapply(pops, check_population, mc.cores = workers)
stopifnot(all(vapply(pieces, is.data.frame, logical(1))))
rows <- do.call(rbind, pieces)
# For China the paper sums regional K and gives each region equal weight in loss.
ks <- aggregate(cbind(ipw_k, dm_k) ~ study + xi, rows, sum)
losses <- aggregate(cbind(ipw_loss, dm_loss) ~ study + xi, rows, mean)
panel <- merge(ks, losses, by = c("study", "xi"))
panel <- merge(panel, ipw_path[c("study", "xi", "K", "causal")], by = c("study", "xi"))
panel <- merge(panel, dm_path[c("study", "xi", "calibrated", "dm_K", "dm_loss")],
               by = c("study", "xi"), suffixes = c("", "_archived"))
stopifnot(nrow(rows) == 1500L, nrow(panel) == 120L, sum(panel$calibrated) == 4L)
check_equal(panel$ipw_k, panel$K, 0)
check_equal(panel$dm_k, panel$dm_K, 0)
check_equal(panel$ipw_loss, panel$causal)
check_equal(panel$dm_loss, panel$dm_loss_archived)
print(panel[panel$calibrated, c("study", "xi", "ipw_k", "ipw_loss", "dm_k", "dm_loss")],
      row.names = FALSE)
cat("Matched unit assignments and losses for both estimators in all",
    nrow(rows), "population-calibration comparisons.\n")

# At the four study calibrations, also rerun every IPW rounding through the
# public entry point. Use the historical SDP matrix for each region/component.
# Equivalent relaxations from another solver need not have the same eigenvectors.
# The temporary bindings below apply only during this test in this R process.
check_rounding <- function(block) {
  W <- block$W
  X <- as.matrix(block$X)
  n <- nrow(W)
  xi <- block$xi
  stopifnot(identical(dim(W), dim(X)), isSymmetric(X))
  external <- sum((W / pmax(rowSums(W), 1)) * (1 - X)) / n
  relaxation <- list(X_matrix = X, objective = external^2 + xi * sum(X) / n^2)
  ns <- asNamespace("CausalClustering")
  signed <- list(X, -X)
  off <- lapply(signed, ns$validate_adjacency_matrix, binary = FALSE)
  # The same six eigensystems are used at every K in the original study code.
  raw <- lapply(signed, ns$embedding_from_search_matrix, n_eig = n, engine = "sdp")
  norm <- lapply(off, ns$spectral_embedding, n_eig = n, normalized = TRUE, binary = FALSE)
  plain <- lapply(off, ns$spectral_embedding, n_eig = n, normalized = FALSE, binary = FALSE)
  index <- function(M, options) {
    if (identical(M, options[[1L]])) return(1L)
    stopifnot(identical(M, options[[2L]]))
    2L
  }
  testthat::local_mocked_bindings(
    sdp_relaxation_solution = function(W, xi, objective_type, k_constraint, box_constraints) {
      stopifnot(identical(W, block$W), xi == block$xi, objective_type == "squared",
                !k_constraint, box_constraints)
      relaxation
    },
    embedding_from_search_matrix = function(my_matrix, n_eig, engine) {
      stopifnot(engine == "sdp")
      raw[[index(my_matrix, signed)]][, seq_len(n_eig), drop = FALSE]
    },
    spectral_embedding = function(W, n_eig, normalized, binary) {
      stopifnot(!binary)
      vectors <- if (normalized) norm else plain
      vectors[[index(W, off)]][, seq.int(n - n_eig + 1L, n), drop = FALSE]
    },
    .package = "CausalClustering"
  )
  ks <- as.integer(sub("^k_", "", names(block$by_k)))
  args <- list(W = W, xi = xi, min_k = min(ks), max_k = max(ks), seed = 123)
  # The three pooled studies postpone refinement until all components are combined.
  if (is.null(block$final)) args$refinement <- FALSE
  fit <- do.call(causal_clustering_algorithm, args)
  explicit <- do.call(causal_clustering_algorithm, c(args, list(estimator = "IPW")))
  stopifnot(identical(fit, explicit))
  check_equal(fit$search_result$objectives, block$by_k)
  rounded <- if (is.null(block$final)) fit$clusters else fit$refinement$initial_clusters
  stopifnot(all(match(rounded, unique(rounded)) == match(block$initial, unique(block$initial))))
  if (!is.null(block$final)) stopifnot(all(fit$clusters == block$final))
  fit$clusters
}

for (study in unique(rows$study)) {
  data <- new.env(parent = emptyenv())
  folder <- file.path(dirname(root), study, "results")
  datafile <- if (study == "Cai") "results_Caietal.RData" else paste0("results_", study, ".RData")
  load(file.path(folder, datafile), data)
  matrices <- readRDS(file.path(folder, "sdp_matrices.rds"))
  groups <- Filter(function(g) g$study == study, pops)
  xi <- unique(panel$xi[panel$study == study & panel$calibrated])
  key <- sprintf("%.2f", xi)
  if (study == "Cai") {
    blocks <- lapply(groups, function(g) {
      source <- data$results_at_3_29[[g$scope]]
      fit <- Filter(function(fit) fit$xi == xi, source$clusters$Causal)[[1L]]
      list(W = source$W, X = matrices[[g$scope]][[key]], xi = xi,
           by_k = fit$objectives, initial = fit$clusters, final = g$labels[, g$summary$selected])
    })
  } else {
    fits <- data$fits[[key]]
    blocks <- lapply(seq_along(fits), function(b) {
      ix <- data$blocks[[b]]
      fit <- fits[[b]]
      list(W = data$W[ix, ix, drop = FALSE], X = matrices[[fit$region]][[key]], xi = xi,
           by_k = fit$by_k, initial = fit$labels)
    })
  }
  rounded <- parallel::mclapply(blocks, check_rounding, mc.cores = workers,
                                mc.preschedule = FALSE, mc.set.seed = FALSE)
  stopifnot(all(vapply(rounded, is.numeric, logical(1L))))
  if (study != "Cai") {
    g <- groups[[1L]]
    labels <- integer(g$n)
    offset <- 0L
    for (b in seq_along(data$blocks)) {
      z <- if (b <= length(rounded)) rounded[[b]] else 1L
      labels[data$blocks[[b]]] <- offset + z
      offset <- offset + max(z)
    }
    labels <- match(labels, unique(labels))
    stopifnot(all(labels == g$initial[, g$summary$selected]))
    final <- refine_causal_clustering_greedy(data$W, labels, xi)
    stopifnot(all(final$clusters == g$labels[, g$summary$selected]))
    check_equal(g$n * final$objective, g$summary$loss[g$summary$selected])
  }
  cat(study, "matched the calibrated rounding, final memberships and default/explicit IPW fits.\n")
}
