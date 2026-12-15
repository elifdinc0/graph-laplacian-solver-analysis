"""Exploratory check of the error left on the largest path after the timed study."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.design import PRIMARY
from src.graphs import grounded_laplacian, make_graph, manufactured_system
from src.solvers import solve


def diagnose(folder):
    """Project forward error onto the analytic lowest eigenmode of the grounded path."""
    cells = pd.read_csv(folder / "cells.csv")
    graph = pd.read_csv(folder / "graphs.csv").query("family == 'path'").nlargest(1, "n").iloc[0]
    n = int(graph.n)
    matrix = grounded_laplacian(make_graph("path", n)[0])
    truth, rhs = manufactured_system(matrix, int(graph.rhs_seed))
    mode = np.sin(np.arange(1, n)*np.pi/(2*n-1))
    mode /= np.linalg.norm(mode)
    np.testing.assert_allclose(matrix @ mode, graph.lambda_min * mode, atol=1e-15)
    rows = []
    for method in ["cg", "jacobi"]:
        x, result, _ = solve(matrix, rhs, truth, method, PRIMARY, trace=True)
        saved = cells.loc[(cells.cell == graph.cell) & (cells.method == method)
                          & (cells.rtol == PRIMARY)].iloc[0]
        assert result["converged"] and result["iterations"] == saved.iterations
        np.testing.assert_allclose(result["relative_error"], saved.relative_error, rtol=1e-7)
        error = truth - x
        share = (mode @ error)**2 / (error @ error)
        rows.append(dict(case=graph["case"], method=method, rtol=PRIMARY,
                         relative_residual=result["relative_residual"],
                         relative_error=result["relative_error"], lambda_min=graph.lambda_min,
                         kappa_bound=graph.kappa * result["relative_residual"],
                         first_mode_squared_error_share=share))
    frame = pd.DataFrame(rows)
    frame.to_csv(folder / "path_error.csv", index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("rerun/results"))
    diagnose(parser.parse_args().folder)
