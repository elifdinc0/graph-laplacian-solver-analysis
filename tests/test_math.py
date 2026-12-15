"""Small, hand-checkable references for the numerical implementation."""

import networkx as nx
import numpy as np
import pytest
from scipy.sparse import csr_matrix, isspmatrix_csr

from src.graphs import grounded_laplacian, make_graph, manufactured_system
from src.solvers import jacobi_inverse, solve
from src.spectrum import spectrum


def test_path_by_hand():
    graph = nx.path_graph(4)
    matrix = grounded_laplacian(graph)
    assert isspmatrix_csr(matrix) and matrix.dtype == np.float64
    np.testing.assert_equal(matrix.toarray(), [[2, -1, 0], [-1, 2, -1], [0, -1, 1]])
    np.testing.assert_equal(matrix @ np.array([1., 2., 3.]), [0., 0., 1.])
    np.testing.assert_equal(jacobi_inverse(matrix) @ np.ones(3), [.5, .5, 1])
    np.testing.assert_equal(grounded_laplacian(graph, 1).toarray(),
                            [[1, 0, 0], [0, 2, -1], [0, -1, 1]])


@pytest.mark.parametrize("family", ["path", "cycle", "grid", "er", "complete"])
@pytest.mark.parametrize("n", [3, 8, 23])
def test_energy_grounding_and_spectra(family, n):
    graph, _ = make_graph(family, n, seed=7, p=.65)
    size = len(graph)
    lap = nx.laplacian_matrix(graph, nodelist=range(size)).toarray()
    np.testing.assert_equal(lap @ np.ones(size), np.zeros(size))
    assert np.linalg.matrix_rank(lap) == size - 1
    matrix = grounded_laplacian(graph)
    dense = matrix.toarray()  # Dense reference is limited to these tiny tests.
    np.testing.assert_equal(dense, dense.T)
    np.testing.assert_equal(dense, lap[1:, 1:])
    x, _ = manufactured_system(matrix, 42)
    z = np.r_[0, x]
    assert x @ matrix @ x == pytest.approx(sum((z[i]-z[j])**2 for i, j in graph.edges))
    assert matrix.nnz == size - 1 + 2*(graph.number_of_edges() - graph.degree(0))
    scale = np.diag(dense.diagonal()**-0.5)
    estimates = spectrum(matrix, family, 42)
    for prefix, array in [("", dense), ("scaled_", scale @ dense @ scale)]:
        vals = np.linalg.eigvalsh(array)
        assert vals[0] > 0
        for key, value in [("lambda_min", vals[0]), ("lambda_max", vals[-1]),
                           ("kappa", vals[-1]/vals[0])]:
            assert estimates[prefix + key] == pytest.approx(value, rel=1e-8)


def test_random_graph_rejection_and_reproducibility():
    with pytest.raises(RuntimeError):
        make_graph("er", 12, p=0, seed=123, max_attempts=2)
    g1, log = make_graph("er", 40, p=.09, seed=67)
    g2, log2 = make_graph("er", 40, p=.09, seed=67)
    assert log == log2 and nx.utils.graphs_equal(g1, g2)
    assert len(g1) == 40 and nx.is_connected(g1)
    assert all(not row["connected"] for row in log[:-1]) and log[-1]["connected"]


@pytest.mark.parametrize("graph", [nx.empty_graph(3), nx.DiGraph([(0, 1)]),
                                   nx.Graph([(0, 0), (0, 1)]), nx.MultiGraph([(0, 1)])])
def test_invalid_graphs(graph):
    with pytest.raises(ValueError):
        grounded_laplacian(graph)


@pytest.mark.parametrize("method", ["direct", "cg", "jacobi"])
def test_solve_and_trace(method):
    matrix = grounded_laplacian(make_graph("grid", 25)[0])
    truth, rhs = manufactured_system(matrix, 19)
    x, metrics, _ = solve(matrix, rhs, truth, method, 1e-10)
    np.testing.assert_allclose(x, truth, atol=1e-8)
    assert metrics["converged"] and metrics["relative_residual"] <= 1e-10
    assert metrics["total_s"] == metrics["setup_s"] + metrics["solve_s"]
    assert (metrics["setup_s"] > 0) == (method == "jacobi")
    if method == "direct":
        assert metrics["iterations"] is None and metrics["info"] is None
    else:
        _, final, trace = solve(matrix, rhs, truth, method, 1e-10, trace=True)
        assert "total_s" not in final and final["info"] == 0
        assert len(trace) == metrics["iterations"] + 1
        assert trace[0] == 1 and trace[-1] == pytest.approx(metrics["relative_residual"])


def test_complete_graph_and_regular_scaling():
    for graph in [nx.complete_graph(17), nx.cycle_graph(16)]:
        matrix = grounded_laplacian(graph)
        truth, rhs = manufactured_system(matrix, 5)
        counts = [solve(matrix, rhs, truth, m, 1e-8)[1]["iterations"]
                  for m in ["cg", "jacobi"]]
        assert counts[0] == counts[1]
        if len(graph) == 17:
            assert counts[0] == 2


def test_failed_solve_and_invalid_diagonal():
    matrix = grounded_laplacian(nx.path_graph(32))
    truth, rhs = manufactured_system(matrix, 7)
    _, metrics, _ = solve(matrix, rhs, truth, "cg", 1e-12, maxiter=1)
    assert not metrics["converged"] and metrics["status"] == "iteration_limit"
    with pytest.raises(ValueError):
        jacobi_inverse(csr_matrix([[1., 0.], [0., 0.]]))

@pytest.mark.parametrize("entry,expected", [(0.0, "residual_above_threshold"),
                                             (np.nan, "nonfinite")])
def test_bad_solution_is_rejected_even_with_zero_info(monkeypatch, entry, expected):
    """A reported convergence flag alone cannot override a failed external check."""
    matrix = grounded_laplacian(nx.path_graph(6))
    truth, rhs = manufactured_system(matrix, 7)

    def inaccurate_cg(matrix, rhs, **options):
        return np.full_like(rhs, entry), 0

    monkeypatch.setattr("src.solvers.cg", inaccurate_cg)
    _, metrics, _ = solve(matrix, rhs, truth, "cg", 1e-8)
    assert not metrics["converged"] and metrics["status"] == expected


def test_grounded_path_first_mode_and_error_bound():
    n = 50
    matrix = grounded_laplacian(nx.path_graph(n))
    truth, rhs = manufactured_system(matrix, 17)
    mode = np.sin(np.arange(1, n)*np.pi/(2*n-1))
    diag = spectrum(matrix, "path", 1)
    np.testing.assert_allclose(matrix @ mode, diag["lambda_min"] * mode, atol=1e-14)
    x, metrics, _ = solve(matrix, rhs, truth, "cg", 1e-4)
    assert metrics["relative_error"] <= diag["kappa"] * metrics["relative_residual"]
    np.testing.assert_allclose(rhs - matrix @ x, matrix @ (truth - x), atol=1e-14)
