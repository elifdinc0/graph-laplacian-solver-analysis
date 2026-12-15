"""Fair single-RHS solver timings and independent numerical checks."""

from time import perf_counter

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg, spsolve


def jacobi_inverse(matrix):
    """Represent inverse diagonal scaling without materializing a dense matrix."""
    diagonal = matrix.diagonal()
    if np.any(diagonal <= 0) or not np.isfinite(diagonal).all():
        raise ValueError("Jacobi requires a finite positive diagonal.")
    inv = 1.0 / diagonal
    return LinearOperator(matrix.shape, matvec=lambda v: inv * v.ravel(),
                          dtype=matrix.dtype)


def solve(matrix, rhs, truth, method, rtol, *, trace=False, maxiter=None):
    """Return the solution, diagnostics and optional history. Never time traced runs."""
    if method not in {"direct", "cg", "jacobi"}:
        raise ValueError(f"Unknown method: {method}")
    rhs_norm, truth_norm = np.linalg.norm(rhs), np.linalg.norm(truth)
    if min(rhs_norm, truth_norm) == 0:
        raise ValueError("Relative metrics require nonzero reference norms.")
    history = []
    count = 0

    def callback(x):
        nonlocal count
        count += 1
        if trace:
            history.append(np.linalg.norm(rhs - matrix @ x) / rhs_norm)

    setup_s = 0.0
    preconditioner = None
    if method == "jacobi":
        start = perf_counter()
        preconditioner = jacobi_inverse(matrix)
        setup_s = perf_counter() - start

    if method == "direct":
        start = perf_counter()
        x = spsolve(matrix, rhs, permc_spec="COLAMD", use_umfpack=False)
        solve_s = perf_counter() - start
        info = None
    else:
        initial = np.zeros_like(rhs)
        limit = 10 * len(rhs) if maxiter is None else maxiter
        if trace:
            history.append(1.0)  # Relative residual at the zero initial guess.
        start = perf_counter()
        x, info = cg(matrix, rhs, x0=initial, M=preconditioner, rtol=rtol,
                     atol=0.0, maxiter=limit, callback=callback)
        solve_s = perf_counter() - start

    residual = np.linalg.norm(rhs - matrix @ x) / rhs_norm
    error = np.linalg.norm(x - truth) / truth_norm
    if not (np.isfinite(x).all() and np.isfinite([residual, error]).all()):
        status = "nonfinite"
    elif info is not None and info != 0:
        status = "iteration_limit" if info > 0 else "solver_failure"
    elif residual > rtol:
        status = "residual_above_threshold"
    else:
        status = "ok"
    metrics = dict(method=method, iterations=None if method == "direct" else count,
                   info=info, status=status, converged=status == "ok",
                   relative_residual=residual, relative_error=error)
    if not trace:
        metrics.update(setup_s=setup_s, solve_s=solve_s, total_s=setup_s + solve_s)
    return x, metrics, history
