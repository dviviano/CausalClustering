# Changes to the December package

This log tracks changes in `with_modification_CausalClustering-github_Dec` relative to the sibling `CausalClustering-github_Dec` source. Add future entries above the existing ones.

## 2026-12-12 — Estimator selection in the main function (0.1.3)

`causal_clustering_algorithm()` accepts `estimator = "IPW"` by default and `estimator = "difference in means"` for the Appendix C.5.1 design. The latter chooses a partition at each target weight. It can generate IPW candidates or score supplied partitions.

With this package installed, the following command checks unit memberships and losses across the full calibration grid. At the four study calibrations it also replays the public IPW function with the archived SDP matrices and compares omitted and explicit estimator arguments.

```sh
Rscript --vanilla tools/check-four-application-estimators.R ../five_applications 8
```

## 2026-12-12 — Standardized difference in means (0.1.2)

The new `causal_clustering_difference_in_means()` function implements Section C.5.1. It can generate refined Algorithm 1 partitions or reuse a saved library, evaluate several target weights, and incorporate certified IPW lower bounds.

## 2026-12-11 — Default greedy refinement (0.1.1)

After rounding, the scalar and endpoint-regret algorithms apply the empirical move-and-merge search. Pass `refinement = FALSE` to recover the original rounded fit. The same option is available in the simulation functions. The algorithm respects fixed K and size caps and returns the starting partition and edit trace. A one-unit SDP uses its exact primal and dual solution.

The installed package can reproduce the four application tables and simulations using the existing study archive. From this package directory, run the following command with the December analysis located in the neighboring `five_applications` folder.

```sh
Rscript --vanilla tools/check-four-applications.R ../five_applications
```

## 2026-12-02 — Optional Gurobi refinement

Added the standalone `refine_causal_clustering_gurobi(W, fit, time_limit, epsilon)` in [R/gurobi_refinement.R](R/gurobi_refinement.R). Its native R and optional Python Gurobi interfaces solve the same sparse MIQP. The [package README](README.md#optional-gurobi-refinement) shows a complete call.

- For each K, binary memberships assign every vertex to one nonempty cluster, with size at most `floor(gamma_bar*n/K)`. One continuous cut variable per undirected edge equals one exactly when its endpoints have different labels. The squared objective is `xi * sum((sizes/n)^2) + bias^2`, with each edge contributing `(1/degree[i] + 1/degree[j])/n` to bias when cut.
- The best feasible saved rounding for each K supplies the MIP start. If all saved roundings exceed the cap, the function moves excess vertices. A missing rounding gets a balanced start. Each incumbent is evaluated on the supplied graph. An explicitly included Bernoulli design competes as K = n.
- Search visits the smallest outstanding lower bound first. The initial bound is at least `xi/K`. If raw SDPT3 multipliers are available, the function reconstructs a conservative dual bound for the supplied graph, accounting for a possible non-PSD numerical residual. A saved numerical primal objective alone cannot certify a lower bound.
- The output retains the feasible incumbent, bound, solver status, reported Gurobi MIP gap, runtime and node count for each K. The global certificate includes unvisited feasible counts. It returns zero relative error for an attained zero objective and infinite relative error when only a zero lower bound is available for a positive incumbent.
- The [refinement tests](tests/gurobi-refinement.R) compare against enumerated partitions and exercise stopping and feasibility cases. Set `CAUSAL_CLUSTERING_TEST_GUROBI=R` or `python` to run the solver integration tests with that licensed interface.

## 2026-12-02 — Independent SDP constraints

For a scalar calibration, `k_constraint` controls the cluster-size bounds and `box_constraints` controls off-diagonal nonnegativity. The public arguments retain their defaults. Previously, the shared SDP skipped nonnegativity even when `box_constraints` was `TRUE`. **The default now solves one nonnegative SDP across the entire K grid.**

| `k_constraint` | `box_constraints` | Optional constraints on the SDP matrix | Solves per calibration |
|---|---|---|---|
| `FALSE` | `FALSE` | None | One shared |
| `FALSE` | `TRUE` | Off-diagonal nonnegativity | One shared (default) |
| `TRUE` | `FALSE` | Lower and upper cluster-size bounds | One per K |
| `TRUE` | `TRUE` | Cluster-size bounds and off-diagonal nonnegativity | One per K |

The solver expresses the size bounds in variance units, `1/K <= sum(X)/n^2 <= gamma_bar/K`, to improve numerical conditioning. For scalar calibrations, enabling them also filters rounded partitions by the maximum cluster size. For calibration ranges, `k_constraint` controls the rounded size filter. In that case, `box_constraints` applies consistently to the two endpoint SDPs and the shared regret SDP.

For each pair `i < j`, the solver adds one inequality `X_ij >= 0`. Symmetry covers the opposite entry. The unit diagonal and positive semidefiniteness imply `1 - X_ij^2 >= 0`, so the upper bound of one already holds. The box switch now adds `n*(n-1)/2` inequalities. Sparse columns encode the associated slack variables directly for SDPT3.

To reproduce the December shared relaxation, pass both switches explicitly.

```r
fit <- causal_clustering_algorithm(
  W, xi = 1, k_constraint = FALSE, box_constraints = FALSE
)
```

The solver and public interfaces are in [R/clustering.R](R/clustering.R). The [regression test](tests/sdp-constraints.R) checks the four combinations on a six-node cycle, the default, the number of inequalities, and propagation to calibration ranges. For `xi = 1` and `K = 3`, the four fixed-calibration SDP values in the table's order are `1/4`, `5/9`, `4/9`, and `5/9`.
