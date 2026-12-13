# CausalClustering

`CausalClustering` provides tools for designing and evaluating cluster-randomized experiments under network interference. The package implements causal clustering procedures for choosing experimental clusters when units interact through a network and the target estimand is a global treatment effect.

The package is organized around a single main workflow:

1. provide an adjacency matrix for the experimental network;
2. choose a spillover-calibration value `xi`, or provide a grid/range of calibration values;
3. run the causal clustering algorithm;
4. inspect the selected number of clusters, rounding method, bias, variance, objective value, and optimization diagnostics;
5. optionally compare the selected design with baseline clusterings such as epsilon-net, spectral clustering, or Louvain clustering.

## Reference

This package implements methods from:

Viviano, D., Lei, L., Imbens, G., Karrer, B., Schrijvers, O., & Shi, L. (2026). *Causal clustering: design of cluster experiments under network interference*. Manuscript, May 28, 2026.

## Installation

To install this modified copy, run `R CMD INSTALL .` from this directory.

Install the development version from GitHub with:

```r
install.packages("remotes")
remotes::install_github("dviviano/CausalClustering")
```

Load the package with:

```r
library(CausalClustering)
```

Most basic utilities use base R and `stats`. Some optional functionality requires additional packages:

```r
install.packages(c("igraph", "ggplot2", "Matrix"))
```

The recommended engine for the main causal clustering algorithm is the SDP engine. This engine requires `Matrix` and `sdpt3r`.

If `sdpt3r` is not available from CRAN in your R setup, install it from GitHub:

```r
install.packages("remotes")
remotes::install_github("AdamRahman/sdpt3r")
```

On Windows, installing `sdpt3r` from source may require Rtools.

## Quick start

The following example simulates a small network and runs the main clustering algorithm for a single calibration value.

```r
library(CausalClustering)

sim <- simulate_network_data(
  parameters_graph = list(
    n = 60,
    type_graph = "geometric",
    neighb = 2
  )
)

W <- sim$W

fit <- causal_clustering_algorithm(
  W = W,
  xi = 1,
  min_k = 2,
  max_k = 12,
  engine = "sdp",
  methods = available_discretization_methods(),
  refinement = TRUE,
  seed = 123
)

fit$algorithm
fit$selected_k
fit$selected_method
fit$objective
fit$components
fit$Gamma_n
fit$certificate_valid
head(fit$clusters)
```

The returned object contains the selected clustering, the selected number of clusters, the selected rounding method, the realized value of the design objective, and diagnostic information from the optimization step.

## Greedy refinement

Under ordinary cluster randomization with the default IPW estimator, `causal_clustering_algorithm()` refines the selected rounded partition. At each step it considers moving one unit into a neighboring cluster and merging two adjacent clusters. It takes the feasible edit with the largest improvement. At a fixed `xi`, it minimizes squared bias plus `xi` times variance. With a calibration range it minimizes the maximum loss relative to the corresponding endpoint SDP bounds. The procedure stops at a local optimum for these edits.

```r
fit <- causal_clustering_algorithm(W, xi = 1, seed = 123)
rounded <- causal_clustering_algorithm(W, xi = 1, seed = 123, refinement = FALSE)
fit$refinement$initial_k
fit$selected_k
fit$refinement$trace
```

The final partition respects the requested K range and any active cluster-size cap. Setting `min_k = max_k` allows unit moves at fixed K. An explicitly included Bernoulli candidate can have K equal to the number of units. With a scalar calibration, the trace reports loss and gains on the paper's scale of `n * fit$objective`. With a calibration range it reports endpoint regret.

To refine an existing assignment, call `refine_causal_clustering_greedy(W, clusters, xi)`.

## Calibration grids

With the default cluster design and IPW estimator, a grid with multiple weights or a two-endpoint range returns one partition minimizing worst-case endpoint regret. Under saturation, the same grid supplies one target per weight. [Saturation designs](#saturation-designs-appendix-c3)

```r
fit_grid <- causal_clustering_algorithm(
  W = W,
  xi_grid = c(0.2, 0.5, 1, 2),
  min_k = 2,
  max_k = 12,
  engine = "sdp",
  methods = available_discretization_methods(),
  seed = 123
)

fit_grid$algorithm
fit_grid$xi_range
fit_grid$selected_k
fit_grid$selected_method
fit_grid$objective
fit_grid$rho_values
fit_grid$components
```

You can also specify the calibration in the paper's scale using `calibration`, `calibration_grid`, or `calibration_range`. Internally, the package uses

```text
xi = 1 / calibration.
```

## Objective components

For ordinary IPW cluster randomization, the package evaluates the design objective of a partition `clusters` as

```text
xi * variance + bias^2,
```

where `variance` is the normalized sum of squared cluster sizes and `bias` is the average fraction of neighbors assigned to different clusters.

```r
W_small <- matrix(
  c(
    0, 1, 1, 0,
    1, 0, 0, 1,
    1, 0, 0, 1,
    0, 1, 1, 0
  ),
  nrow = 4,
  byrow = TRUE
)

clusters <- c(1, 1, 2, 2)

components <- clustering_objective_components(W_small, clusters)
objective <- compute_causal_clustering_objective(
  W = W_small,
  xi = 1,
  clusters = clusters
)

components
objective
all.equal(objective, components$variance + components$bias^2)
```

## Core functions

### `causal_clustering_algorithm()`

With the default `design = "cluster"`, `estimator = "IPW"` runs the fixed-calibration algorithm at a scalar weight and the endpoint-regret algorithm over a grid or range. Set `estimator = "difference in means"` to select a partition separately at each target weight using Appendix C.5.1.

| Argument group | Inputs |
|---|---|
| Network | `W`, a numeric square adjacency matrix. Nonzero entries define the binary adjacency support. The diagonal is set to zero internally, and nonsymmetric input is symmetrized. |
| Assignment design | `design = "cluster"` (default) randomizes whole clusters. Set `design = "saturation"` for within-cluster randomization with the marginal IPW estimator. |
| Saturation parameters | Supply both `p`, the marginal probability of treatment (`0 < p < 1`), and `rho`, the correlation between assignments of two distinct units in the same cluster (`0 <= rho <= 1`). |
| Calibration | Supply a target using `xi`, `calibration`, `xi_grid`, `xi_range`, `calibration_grid`, or `calibration_range`. For difference in means or saturation, an additional `xi_grid` alongside the target specifies the ordinary IPW source weights. |
| Search range | `min_k`, `max_k`, and optionally `n_eig`. These define the candidate number of clusters and the embedding dimension used for rounding. |
| Engine | `engine = "sdp"` for the semidefinite relaxation, or `engine = "spectral"` for a lightweight scalar-calibration heuristic. |
| Rounding | `methods`, usually from `available_discretization_methods()`. Requested methods are tried and the rounded candidate with the smallest realized objective is selected. |
| Refinement | `refinement = TRUE` (the default) refines the selected IPW rounding, or each IPW candidate for difference in means. Set `refinement = FALSE` to use the original roundings. |
| Optional constraints | `k_constraint`, `gamma_bar`, and `box_constraints`. These control optional size and box constraints for the SDP engine. |
| Reproducibility and storage | `seed`, `try_sign_flip`, `keep_search_matrices`, and `keep_sdp_solutions`. |

Outputs for ordinary IPW cluster randomization

| Output | Meaning |
|---|---|
| `clusters` | Integer cluster labels for the selected design. |
| `selected_k` | Selected number of clusters. |
| `selected_method` | Rounding method that supplied the starting partition. |
| `refinement` | Starting partition, K, objective and accepted edits when refinement is enabled. |
| `objective` | Selected value of the design criterion. For grid/range calls, this is the selected endpoint-regret criterion. |
| `components` | Bias, variance, number of clusters, and cluster sizes for the selected clustering. |
| `Gamma_n` | SDP approximation certificate, when available. |
| `certificate_valid` | Whether the approximation certificate is available and valid for the call. |
| `sdp_lower_bound` or `endpoint_lower_bounds` | SDP lower bound diagnostics, when available. |
| `search_result`, `solutions`, `rho_values` | Rounding candidates and their scores before greedy refinement. |

### `causal_clustering_difference_in_means()`

Use `causal_clustering_algorithm(W, xi = 1, estimator = "difference in means", xi_grid = c(0.5, 1, 2), seed = 123)`. By default, it refines the IPW candidates at each source weight and scores them by squared bias plus the target `xi` times the worst-case difference-in-means variance. Supply `partitions` to score existing designs in network row order. The main function returns the winning labels in `clusters` and the loss in `objective`, with one column of labels per target for a grid. The dedicated `causal_clustering_difference_in_means()` function also returns the labels as a matrix for a single target.

### Saturation designs (Appendix C.3)

Each cluster independently draws a treatment probability `p_k` from a common distribution. Conditional on `p_k`, its members receive treatment independently with that probability. The parameter `p` is the mean of `p_k` across draws, and `rho = Var(p_k) / (p * (1 - p))` determines the within-cluster assignment correlation.

Supply one or more target variance weights in `xi` and the weights for fitting ordinary cluster designs in `xi_grid`. Both accept finite nonnegative values. The function runs Algorithm 1 once per distinct source weight, with greedy refinement by default, and selects one partition per target. If you supply only `xi_grid`, its values serve both purposes.

```r
sat <- causal_clustering_algorithm(
  W, design = "saturation", p = 0.4, rho = 0.6,
  xi = c(0.5, 1), xi_grid = c(0, 0.1, 0.25, 0.5, 0.75, 1, 1.5), seed = 123
)
sat$selected[, c("xi", "xi_p", "xi_tilde", "source_xi", "K", "squared_bias",
                 "weighted_variance", "objective", "grid_min_objective")]
```

For each target, the function computes `xi_p = xi / (4*p*(1-p))` and identifies the fitted partition with the lowest saturation loss. Let `b_star` be that partition’s ordinary bias and `h` the share of units with at least one neighbor. For `0 < rho < 1` and positive `b_star`, the function returns the fit at the source weight nearest `xi_tilde = xi_p*b_star / (rho*b_star + (1-rho)*h)`. If `b_star` is zero, it selects the zero-bias fit with the smallest sum of squared cluster shares.

At `rho = 0`, assignments are independent Bernoulli and every partition has the same loss. The smallest source weight supplies representative labels. At `rho = 1`, whole clusters receive treatment together and the function selects the source weight nearest `xi_p`. When `p = 0.5`, `xi_p` equals the original target `xi`.

`sat$clusters` contains the selected labels, with one column per target when several are supplied. In `sat$selected`, `objective` is the sum of `squared_bias` and `weighted_variance`. Comparing it with `grid_min_objective` shows how much loss, if any, the nearest-weight selection adds on the supplied grid.

### `clustering_objective_components()`

Computes the two parts of the design objective for an existing clustering.

Inputs:

- `W`: adjacency matrix;
- `clusters`: cluster labels with length `nrow(W)`.

Outputs:

- `variance`: `n^{-2} sum_k n_k^2`;
- `bias`: average fraction of neighbors assigned to different clusters;
- `num_clusters`: number of distinct clusters;
- `cluster_sizes`: cluster-size vector.

### `compute_causal_clustering_objective()`

Computes the realized scalar design objective for an existing clustering.

Inputs:

- `W`: adjacency matrix;
- `xi`: nonnegative calibration value;
- `clusters`: cluster labels;
- `objective_type`: currently must be `"squared"`.

Output:

- numeric scalar equal to `xi * variance + bias^2`.

### `simulate_network_data()`

Simulates covariates, a network, treatment assignments, and outcomes under a first-order network-interference model.

Inputs:

- `parameters_graph`: graph-generation settings;
- `parameters_model`: outcome-model settings;
- `D`: optional treatment vector;
- `W`: optional adjacency matrix;
- `seed`: optional random seed.

Output:

- a list containing simulated outcomes, covariates, treatment assignments, network matrices, and estimand summaries.

## Secondary functions

| Function | Purpose |
|---|---|
| `available_discretization_methods()` | Lists supported rounding and discretization methods. |
| `causal_clustering_algorithm1()` | Fixed-calibration wrapper. |
| `causal_clustering_algorithm2()` | Endpoint-regret wrapper for calibration ranges. |
| `adaptive_causal_clustering()` | Convenience wrapper for calibration grids or ranges. |
| `cluster_epsilon_net()` | Epsilon-net baseline clustering. |
| `cluster_louvain_membership()` | Louvain community-detection baseline. |
| `cluster_spectral()` | Spectral-clustering baseline. |
| `assign_cluster_treatment()` | Assigns treatment at the cluster level. |
| `run_single_network()` | Runs one network simulation and compares clustering procedures. |
| `simulate_network_grid()` | Runs a grid of network simulations. |
| `plot_objective_path()` | Plots objective and selected-cluster paths. |
| `plot_mse_path()` | Plots weighted MSE, bias, variance, and cluster-count paths. |

## Input requirements

The main input is an adjacency matrix `W`:

- `W` must be a numeric square matrix;
- nonzero entries define the binary adjacency support;
- diagonal entries are set to zero internally;
- nonsymmetric input is symmetrized internally;
- missing or non-finite entries are not allowed.

## Calibration parameters

The tuning parameter `xi` controls the tradeoff between the two pieces of the design criterion:

```text
xi * variance + bias^2.
```

Larger values of `xi` place more weight on the variance component and typically favor more clusters. Smaller values place more weight on reducing cross-cluster exposure and typically favor fewer, larger clusters.

The package also accepts `calibration`, where

```text
xi = 1 / calibration.
```

## Discretization methods

Available methods can be inspected with:

```r
available_discretization_methods()
```

Currently supported methods are:

```r
c(
  "kmeans",
  "hierarchical",
  "spectral_norm_kmeans",
  "spectral_unnorm_kmeans",
  "spectral_norm_hierarchical",
  "spectral_unnorm_hierarchical"
)
```

When more than one method is supplied, each method is applied after the relaxation step. The package evaluates the realized design objective for each rounded candidate and selects the best one.

## SDP engine diagnostics

With `engine = "sdp"`, returned objects may include SDP diagnostics:

```r
fit$Gamma_n
fit$certificate_valid
fit$sdp_lower_bound
```

For a scalar calibration, `k_constraint = FALSE` solves one SDP across the K grid. With `k_constraint = TRUE`, each K has its own SDP with cluster-size bounds, and rounding filters out partitions that exceed the size cap.

In either mode, `box_constraints = TRUE` adds `X_ij >= 0` for every `i < j`. The default is `k_constraint = FALSE, box_constraints = TRUE`. Set both switches to `FALSE` to reproduce the original shared relaxation. For calibration ranges, `box_constraints` applies to both endpoints and the regret SDP, and `k_constraint` controls the size filter on the rounded partitions.

## Optional Gurobi refinement

After a fixed-calibration SDP fit, call `refine_causal_clustering_gurobi()` to improve the rounded partition or tighten its optimality certificate. The ordinary clustering functions run the SDP and rounding workflow on their own.

```r
fit <- causal_clustering_algorithm(
  W, xi = 1, min_k = 2, max_k = 8, seed = 1, keep_sdp_solutions = TRUE
)
refined <- refine_causal_clustering_gurobi(W, fit, time_limit = 60, epsilon = 0.01)
refined[c("objective", "lower_bound", "epsilon", "target_met", "stop_reason")]
refined$per_k
```

Use the same adjacency matrix and vertex order as the fit. The 60 seconds are shared across K. The requested `epsilon = 0.01` means that the returned objective may exceed the globally optimal risk by at most 1% when `target_met` is true. On a time limit, inspect the **achieved** `epsilon`. The per-K `gurobi_mipgap` uses Gurobi's incumbent as its denominator. The paper's global epsilon uses the smallest lower bound across all feasible K.

The default backend uses the optional Gurobi R package and a working license. For an environment with `reticulate`, `gurobipy`, NumPy and SciPy, supply `backend = "python"`. A saved fit with default storage also works. Retaining the raw SDP solutions as above provides dual multipliers for stronger starting bounds.

## Lightweight spectral approximation

The package can also be used without an SDP solver for exploratory work. The spectral engine evaluates the same squared-bias objective after rounding, but it does not solve the semidefinite relaxation and does not provide the SDP lower bound or approximation certificate.

```r
fit_spectral <- causal_clustering_algorithm(
  W = W,
  xi = 1,
  min_k = 2,
  max_k = 12,
  engine = "spectral",
  methods = available_discretization_methods(),
  seed = 123
)

fit_spectral$selected_k
fit_spectral$selected_method
fit_spectral$objective
fit_spectral$components
```

## Comparing clustering methods

The following example uses the spectral engine so that it can run without an SDP solver.

```r
out <- run_single_network(
  seed = 123,
  parameters_graph = list(
    type_graph = "geometric",
    n = 100,
    neighb = 2
  ),
  xi_seq = seq(0.1, 5, by = 0.5),
  min_k = 2,
  max_k = 20,
  include_louvain = TRUE,
  engine = "spectral",
  objective_type = "squared",
  methods = available_discretization_methods()
)

head(out$results)

plots <- plot_objective_path(out$results)
plots$plot_objective
plots$plot_num_clusters
```
