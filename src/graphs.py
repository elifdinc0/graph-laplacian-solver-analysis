"""Connected, simple, unweighted graphs and grounded Laplacians."""

from math import sqrt

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix


def make_graph(family, target, *, p=None, seed=None, max_attempts=100):
    """Return a graph with integer labels and a log of random generation attempts."""
    if target < 3:
        raise ValueError("At least three vertices are required.")
    if family == "path":
        return nx.path_graph(target), []
    if family == "cycle":
        return nx.cycle_graph(target), []
    if family == "complete":
        return nx.complete_graph(target), []
    if family == "grid":
        side = round(sqrt(target))
        grid = nx.grid_2d_graph(side, side)
        return nx.convert_node_labels_to_integers(grid, ordering="sorted"), []
    if family != "er":
        raise ValueError(f"Unknown graph family: {family}")
    if seed is None or p is None or not 0 <= p <= 1:
        raise ValueError("Supply an integer seed and a probability in [0, 1].")

    attempts = []
    for attempt in range(max_attempts):
        draw_seed = int(seed) + attempt
        graph = nx.fast_gnp_random_graph(target, p, seed=draw_seed)
        connected = nx.is_connected(graph)
        attempts.append(dict(attempt=attempt + 1, draw_seed=draw_seed,
                             edges=graph.number_of_edges(), connected=connected))
        if connected:
            return graph, attempts
    raise RuntimeError(f"No connected graph in {max_attempts} attempts (seed={seed}).")


def grounded_laplacian(graph, anchor=0):
    """Delete one row and column of L in sorted vertex order, retaining full degrees."""
    if graph.is_directed() or graph.is_multigraph() or nx.number_of_selfloops(graph):
        raise ValueError("Expected a simple undirected graph.")
    if anchor not in graph or len(graph) < 2 or not nx.is_connected(graph):
        raise ValueError("A connected graph and a valid anchor are required.")
    nodes = sorted(graph)
    lap = nx.laplacian_matrix(graph, nodelist=nodes, weight=None)
    keep = np.arange(len(nodes)) != nodes.index(anchor)
    matrix = csr_matrix(lap[keep, :][:, keep], dtype=np.float64)
    matrix.sort_indices()
    return matrix


def manufactured_system(matrix, seed):
    """Generate a known solution and its matching right-hand side."""
    truth = np.random.default_rng(seed).standard_normal(matrix.shape[0])
    return truth, matrix @ truth
