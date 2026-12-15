# Experimental protocol

Written before running the benchmark. This local design note is not a public preregistration.
The question is how graph structure affects a **single right-hand side** solved from scratch.
All comparisons below are descriptive. Timing repeats measure jitter, not independent graphs.

## Questions and predictions

| ID | Question | Prediction and reason |
|---|---|---|
| H1 | Does increasing size cost time? | For each family and solver the last size costs more than the first. Larger sparse products or larger factors require more work. No claim of monotonicity at intermediate sizes. |
| H2 | How does density affect time at fixed order? | At 500 vertices the highest probability costs more than the lowest for both direct and plain CG. Additional entries make multiplication and often elimination more expensive, although shorter iteration sequences may offset this. |
| H3 | Does topology change CG convergence? | At target 1,000, plain CG takes more iterations on each of path and cycle than on the square grid, then fewer on random graphs and fewest on the complete graph. Long chains support slowly varying, low-energy modes. The complete case has just two distinct eigenvalues. |
| H4 | When does Jacobi help? | At target 1,000, on random graphs Jacobi reduces both median iterations and median total time relative to CG. Variable degrees give scaling room to help. On cycles and complete graphs the diagonal is scalar, so expect equal counts in exact arithmetic and no systematic gain. |
| H5 | Does worse conditioning imply more iterations? | Expect positive Spearman rank correlation between the grounded condition number and plain CG count over size cells, one point per family and size. The energy-norm bound motivates a trend, not a deterministic ordering. |
| H6 | What does tighter tolerance buy? | Moving from 1e-4 to 1e-10 on the same path, grid and random cases at target 1,000 should lower relative solution error and raise total time for both iterative methods. Check each pair of endpoints separately. Early termination and discrete jumps can produce ties. |

## Design and analysis rules

- Size arm. Target 100, 250, 500, 1,000 and 2,000. Path, cycle, nearest square grid, and connected G(n,p) with p = 12/(n-1). Complete graphs stop at 1,000 to bound NetworkX, sparse storage and factor memory. The random arm controls expected degree before conditioning, not density.
- Density arm. At n = 500 generate connected G(n,p) for p = 0.02, 0.04, 0.08, 0.16, 0.32, 0.64. Report realized density. Varying p changes degree distribution and spectrum too.
- Five graph draws per random cell, one instance for deterministic families. Reject disconnected draws, retain n and log every attempt. Stop after 100 failed attempts. No edits to force connectivity. Independent graph seeds from master 20261215. One standard normal reference vector per actual n, shared even across graph draws. Ground vertex 0 (corner of row-major grid, endpoint of path).
- Primary relative tolerance 1e-8. The tolerance arm adds 1e-4, 1e-6 and 1e-10 to the same size-arm instances in H6, iterative solvers only. Use a zero initial guess, zero absolute tolerance and a cap of 10(n-1) iterations. Direct solves have no tolerance parameter. The same independent relative residual threshold of 1e-8 is used to validate direct results.
- Float64 CSR. One untimed warm-up per solver per configuration, then six timed repetitions, balancing method position using all permutations (three cycles of both orders for two solvers). Shuffle cases and permutation order deterministically. Request one thread for numerical libraries. Use perf_counter. Include factorization in direct solve. For Jacobi report setup, solve and their sum. Exclude input construction, condition estimation, validation and histories. Count iterations with a minimal callback. Repeat primary iterative solves separately for residual histories.
- Require successful solver exit, finite output and recomputed relative residual at or below the threshold. Preserve failed runs and flag incomplete groups. Compute statistics from successes only. Require complete cells for hypothesis comparisons. Across times report median, mean, sample standard deviation and quartiles per instance. Within a cell take medians of per-instance medians, giving every graph equal weight. Use the same rule for counts and errors. Report time IQR with its sampling unit identified. Do not interpret it as a confidence interval.
- Compute the spectral ratio on the grounded matrix, separately from the scaled ratio. Use analytical spectra when available and sparse symmetric extremal eigenvalue estimation otherwise. Do not use the full singular Laplacian's second eigenvalue in place of the smallest grounded eigenvalue.
