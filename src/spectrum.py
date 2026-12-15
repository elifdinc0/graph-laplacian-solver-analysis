"""Spectral diagnostics for the fixed graph families, outside the timing loop."""

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh


def sparse_extremes(matrix, seed):
    """Estimate extremal eigenvalues of a sparse SPD matrix using ARPACK."""
    size = matrix.shape[0]
    v = np.random.default_rng(seed).standard_normal(size)
    opts = dict(k=1, return_eigenvectors=False, v0=v, tol=1e-10)
    # Shift-invert avoids slow convergence near zero, at the cost of a sparse LU.
    low = eigsh(matrix, sigma=0.0, which="LM", **opts)[0]
    high = eigsh(matrix, which="LA", **opts)[0]
    if not 0 < low <= high or not np.isfinite(high):
        raise ArithmeticError("Invalid spectral estimate.")
    return low, high


def spectrum(matrix, family, seed):
    """Use the specified grounding: path endpoint, cycle vertex or grid corner."""
    n = matrix.shape[0] + 1
    if family == "path":
        # Use sines to avoid catastrophic cancellation in 2 - 2 cos(theta).
        low = 4 * np.sin(np.pi / (4*n - 2))**2
        high = 4 * np.cos(np.pi / (2*n - 1))**2
        scaled_low = 2 * np.sin(np.pi / (4*(n-1)))**2
        scaled_high = 2 - scaled_low
    elif family == "cycle":
        low = 4 * np.sin(np.pi / (2*n))**2
        high = 4 - low
        scaled_low, scaled_high = low / 2, high / 2
    elif family == "complete":
        low, high = 1.0, float(n)
        scaled_low, scaled_high = low / (n-1), high / (n-1)
    elif family in {"grid", "er"}:
        low, high = sparse_extremes(matrix, seed)
        scale = diags(1 / np.sqrt(matrix.diagonal()))
        scaled_low, scaled_high = sparse_extremes(scale @ matrix @ scale, seed)
    else:
        raise ValueError(f"Unknown family: {family}")
    return dict(spectrum_method="eigsh" if family in {"grid", "er"} else "formula",
                lambda_min=low, lambda_max=high, kappa=high / low,
                scaled_lambda_min=scaled_low, scaled_lambda_max=scaled_high,
                scaled_kappa=scaled_high / scaled_low)
