# Graph Laplacian Systems: An Experimental Study of Solver Performance, Convergence, and Graph Topology

**Independent undergraduate computational study** · Python 3.13 · [Report](report/study.pdf) · [Protocol](experiments/protocol.md) · [Notebook](notebooks/explore.ipynb) · [Data dictionary](results/README.md)

How much does graph structure change the cost of solving a sparse linear system? At roughly 1,000 vertices, conjugate gradient (CG) took **999 iterations on a path, 183 on a square grid, 36 on a random graph family and 2 on a complete graph**. On the random graphs, Jacobi scaling reduced the median count from 36 to 22 and the median time including setup by 30.1%. On the grid, a smaller iteration count gave little measurable time advantage.

![Median total time in milliseconds versus actual graph order for five families](figures/nodes_time.png)

*Both axes are logarithmic. Whiskers show the interquartile range (IQR) and can be smaller than the symbols. The random-graph IQR describes five graph medians. Other IQRs describe six timings on one graph.*

## Motivation and scope

Gao, Kyng and Spielman [1] investigate efficient preconditioning for Laplacian and related diagonally dominant systems. Eliminating a vertex can connect all its neighbors. Their approach samples these updates to construct an approximate Cholesky factor for preconditioned CG. The [Algorithms and Optimization Group at ETH Zurich](https://algopt.inf.ethz.ch/) combines graph algorithms, optimization and numerical linear algebra.

This project asks what a much simpler preconditioner can accomplish using just the diagonal. It compares established SciPy methods on synthetic input graphs with measured solver performance. It introduces no new algorithm and neither implements nor reproduces AC(k).

## Model and methods

For a connected undirected simple graph with adjacency matrix $A$ and degree matrix $D$, the combinatorial Laplacian $L=D-A$ satisfies $L\mathbf{1}=0$. Its quadratic form is

$$
z^\top Lz=\sum_{\{i,j\}\in E}(z_i-z_j)^2.
$$

Zero energy forces equal values along every edge, hence a constant vector. Fixing $z_0=0$ and removing row and column 0 gives a symmetric positive definite principal submatrix $B$. For any nonzero reduced vector, its zero extension is nonconstant, so its energy is strictly positive. The original degrees stay in the diagonal. Each test uses a known standard normal vector $x_*$ and $b=Bx_*$. The corresponding full load at the grounded vertex is the negative sum of the retained loads.

| Method | Implementation | Cost and assumptions |
|---|---|---|
| Sparse direct | `spsolve`, SuperLU, COLAMD ordering | General nonsingular systems. Factorization is paid on each call. Fill can dominate memory and time. |
| CG | `cg` with zero initial guess | SPD systems. Each iteration works with a sparse matrix-vector product, dot products and vector updates. |
| Jacobi PCG | `cg` with a `LinearOperator` applying $P^{-1}$, $P=\mathrm{diag}(B)$ | Positive diagonal. Setup and application cost time. Scalar diagonals change no eigenvalue ratios. |

The relevant spectral ratios are $\kappa_2(B)$ and $\kappa_2(P^{-1/2}BP^{-1/2})$. The code uses analytical eigenvalues for the endpoint-grounded path, cycle and complete graph. For the remaining families, sparse `eigsh` estimates the largest eigenvalue directly and the smallest by shift-invert. These diagnostics can require an additional sparse factorization. They are excluded from solver timings.

## Questions and evidence

The [six predictions and decision rules](experiments/protocol.md) were written before running the benchmark. The observations below refer to the first execution. They are descriptive and conditional on this design.

| Question | Observed result |
|---|---|
| H1 · How does cost grow with order? | Supported at the endpoints for all 15 family-method pairs. From 100 to 2,000 path vertices, direct time grew 7.9-fold and CG time 43.7-fold. |
| H2 · Does density increase time at fixed order? | Partly supported. At 500 vertices, increasing edge probability from 0.02 to 0.64 raised CG time from 0.798 to 2.293 ms, while direct time fell from 9.809 to 7.867 ms. The direct-time prediction failed. |
| H3 · Does topology affect convergence? | The predicted CG ordering held at target 1,000. Both path and cycle needed 999 steps, followed by the grid, random and complete cases. |
| H4 · When does Jacobi help? | At 1,000 random vertices it saved time on all five graphs. Cycle and complete counts were unchanged at every size. |
| H5 · Does conditioning predict CG work? | Positive association, Spearman $\rho=0.973$ across 24 size cells. Complete graphs took two steps even as $\kappa_2(B)$ rose from 100 to 1,000. |
| H6 · What does tighter tolerance buy? | Each of six method-family comparisons had lower median solution error and higher median time at $10^{-10}$ than at $10^{-4}$. Intermediate improvements could plateau. |

### Primary comparison near 1,000 vertices

All times are medians in milliseconds including setup. The last column lists CG and Jacobi PCG iterations, respectively. Random graph entries are medians across five instance medians.

| Family | Actual $n$ | $\mathrm{nnz}(B)$ | Sparse LU | CG | Jacobi PCG | Steps |
|---|---:|---:|---:|---:|---:|---:|
| Path | 1,000 | 2,995 | 0.253 | 25.809 | 27.340 | 999 / 999 |
| Cycle | 1,000 | 2,995 | 0.258 | 25.879 | 27.453 | 999 / 999 |
| Grid | 1,024 | 4,987 | 1.545 | 5.058 | 5.047 | 183 / 170 |
| Erdős–Rényi | 1,000 | 13,103 | 66.639 | 1.233 | 0.862 | 36 / 22 |
| Complete | 1,000 | 998,001 | 40.037 | 3.115 | 3.714 | 2 / 2 |

**Residual and solution error can diverge.** On the 2,000-vertex path, plain CG stopped after 1,971 steps with relative residual $9.52\times10^{-9}$ and relative error $4.86\times10^{-3}$. An [exploratory projection](results/path_error.csv) after the main experiment attributed 99.98% of the squared error to the lowest eigenmode. Multiplication by its small eigenvalue attenuates its contribution to the residual.

![Explicitly recomputed relative residuals for the path, grid and first random draw](figures/convergence.png)

*The horizontal dotted line marks the stopping threshold. The panels use different iteration ranges. The right panel shows draw 0, while the table reports medians.*

[Density](figures/density_time.pdf) · [Residuals](figures/nodes_residual.pdf) · [Spectral conditioning](figures/condition_iterations.pdf) · [CG and Jacobi](figures/cg_jacobi.pdf) · [Tolerance sweep](figures/tolerance.pdf) · [All PNG and PDF files](figures/)

## Experimental design

- **Size**. Targets are 100, 250, 500, 1,000 and 2,000 vertices. Grids have 100, 256, 484, 1,024 and 2,025 vertices. Complete graphs stop at 1,000 to limit memory. For random graphs, $p=12/(n-1)$ holds the expected degree fixed before conditioning on connectivity.
- **Density**. At $n=500$, six independent random-graph groups use $p$ from 0.02 to 0.64. Disconnected draws would be rejected and regenerated without changing $n$. All 55 first draws were connected.
- **Pairing**. All methods see the same float64 CSR matrix, vertex 0, right-hand side and truth. Master seed 20261215 generates separate recorded seeds. Graphs with equal actual order share one reference vector. The grid anchor is a corner.
- **Timing**. One warm-up per configuration, then six rounds with balanced method order. `time.perf_counter` measures solve and Jacobi setup separately. Validation, graph construction, spectral estimates and separately recorded histories are outside the timer. Iteration counting is included.
- **Validation**. Both iterative methods use `rtol=1e-8`, `atol=0` and a cap of $10(n-1)$ iterations. The tolerance sweep adds three thresholds on the same path, grid and five random graphs near 1,000 vertices. A successful solve needs finite output, successful return and independently recomputed $\|b-Bx\|_2/\|b\|_2$ within tolerance. Direct solves are checked at $10^{-8}$. Forward error is $\|x-x_*\|_2/\|x_*\|_2$.
- **Accounting**. 74 systems, 264 solver-tolerance configurations and 1,584 timed trials, all passing. Each run also contains 148 independent trace recordings. [Instance summaries](results/summary.csv) report median, mean, sample standard deviation and quartiles. [Cell summaries](results/cells.csv) give each graph equal weight.

## Reproduction

The reference run used CPython 3.13.7 on macOS 26.2 arm64. The [environment record](results/environment.json) lists numerical packages, thread requests, source checksums and timestamps. The dependency lock includes Jupyter, Pytest and PDF tools. If the local environment already exists, activate it and skip its creation. Use a clean Python 3.13 environment. Run the following commands from this directory.

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
python -m pytest -q
python -m experiments.compare
```

The comparison checks the two archived runs, which agreed on all non-timing measurements. In a separate run, the student repeated all 1,584 trials and ran all 31 tests. Every non-timing measurement matched the archive and all tests passed.

To make **fresh measurements**, choose an empty output directory. The defaults below preserve the archived data.

```bash
python -m experiments.run --out rerun/results
python -m experiments.verify rerun/results
python -m experiments.path_error rerun/results
python -m experiments.plot --data rerun/results --out rerun/figures
jupyter notebook notebooks/explore.ipynb
```

The notebook reads the archived CSVs by default. Change its data directory to explore a rerun. To compare an identical local stack exactly, use `python -m experiments.compare results rerun/results`. Hardware, numerical libraries and rounding can change runtimes and stopping iterations. The [report source](report/build.py) rebuilds the **archived study** with `python report/build.py`. Interpret fresh results separately.

## Limitations

This single-machine study uses modest unweighted graphs, one anchor and one manufactured solution per order. Five random draws give limited coverage. Changing density also changes the spectrum. No memory peaks or factor fill were measured. Repeated timings are dependent on local system load. The direct solver pays for a fresh factorization every time. Conclusions may change for repeated right-hand sides or stronger preconditioners.

**Acknowledgment.** OpenAI Codex helped design the study, wrote and debugged the code, ran the experiments and drafted the analysis and documentation.

[MIT license](LICENSE) · [Software citation](CITATION.cff) · [Matematik ve kod rehberi (Türkçe)](docs/rehber-tr.md)

## References

1. Y. Gao, R. Kyng and D. A. Spielman (2026). [AC(k): Robust Solution of Laplacian Equations by Randomized Approximate Cholesky Factorization](https://doi.org/10.1137/24M1673577). *SIAM Journal on Scientific Computing*, 48(3). [Author manuscript](https://rasmuskyng.com/papers/GKS25.pdf).
2. M. R. Hestenes and E. Stiefel (1952). [Methods of Conjugate Gradients for Solving Linear Systems](https://nvlpubs.nist.gov/nistpubs/jres/049/jresv49n6p409_a1b.pdf). *Journal of Research of the National Bureau of Standards*, 49(6).
3. R. Barrett et al. [Templates for the Solution of Linear Systems](https://netlib.org/templates/templates.pdf). SIAM, electronic edition, chapters 2–3.
4. J. Demmel (2009). [MA 221, Lecture 26. CG convergence and preconditioning](https://people.eecs.berkeley.edu/~demmel/ma221_Fall09/Lectures/Lecture_26.html). UC Berkeley.
5. Implementation references. SciPy [cg](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.cg.html), [spsolve](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.spsolve.html), [eigsh](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html) and NetworkX [laplacian_matrix](https://networkx.org/documentation/stable/reference/generated/networkx.linalg.laplacianmatrix.html).
