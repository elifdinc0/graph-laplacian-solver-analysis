# Reading the measurements

The top-level files describe the **first** run. `replay/` is a separately timed repetition of the full design with identical inputs. Both directories are included so the comparison is auditable. No results are pooled. See [protocol](../experiments/protocol.md) for six predictions recorded before measurement.

| File | Unit | How to use it |
|---|---|---|
| `environment.json` | One execution | UTC interval, software, OS, architecture, thread requests, seeds and SHA-256 of the measured source and protocol. |
| `graphs.csv` | One accepted graph | Join on `case`. `target` is requested order, `n` the actual vertex count. `edges` and `density` refer to the original graph. `nnz` counts entries after grounding. `degree_cv` uses the population standard deviation of all original degrees divided by their mean. |
| `draws.csv` | One random draw, including rejections | `graph_seed` is the first seed. `draw_seed` is the seed used on this attempt. `connected` and `edges` record the outcome. Deterministic graphs do not use this table. |
| `runs.csv` | One timed solve | Key `case, rtol, repeat, method`. `position` records order in a round. `rtol` is the validation threshold for every method and is passed only to iterative solvers. Blank `info` and `iterations` mean inapplicable to sparse LU. |
| `traces.csv` | One iteration of a separate, untimed run | Key `case, method, iteration`. Includes step zero. The relative residual is recomputed from the iterate. `final_status` describes that trace's final solve. |
| `summary.csv` | One graph, method and tolerance | Successful repeats only for metrics. Suffixes `_median`, `_mean`, `_std` (sample, ddof=1), `_q25` and `_q75`. Compare `successes` with `attempts` before interpreting. |
| `cells.csv` | One design cell, method and tolerance | Median of per-instance medians, or the single instance. `instances` counts graphs. `complete` requires every attempted solve to pass. Time quartiles use the five graph medians for random graphs and six timed solves otherwise. |
| `path_error.csv` | One post hoc projection per iterative method, first run only | Untimed reconstruction of the largest path. The share is the square of the projection onto the unit lowest eigenvector divided by the squared Euclidean error. |

All fields ending in `_s` use seconds. `graph_s` includes generation and any rejection. `matrix_s` includes validation, Laplacian assembly, grounding and CSR preparation. `rhs_s` includes generating the known solution and multiplying. `spectrum_s` covers both spectral ratios. These four measurements are one-off diagnostics per input and are excluded from solver statistics. `total_s = setup_s + solve_s` **per trial**. Medians taken separately need not add up.

`kappa` is the extremal eigenvalue ratio of the grounded matrix. `scaled_kappa` refers to symmetric Jacobi scaling. `lambda_min` and `lambda_max` have corresponding `scaled_` fields. `relative_error` and `relative_residual` use Euclidean norms and are dimensionless. `status` can be `ok`, `nonfinite`, `iteration_limit`, `solver_failure` or `residual_above_threshold`. Only `ok` passes.

The tolerance sweep reuses the primary rows at `rtol = 1e-8`. Filter `arm == "size"` **and** `rtol == 1e-8` for the 24 primary family-size cells. Exact cross-run checks are intentionally strict and may fail on a different numerical stack.
