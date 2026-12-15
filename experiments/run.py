"""Run from the repository root with python -m experiments.run --out rerun/results."""

import argparse
import hashlib
import json
import os
import platform
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

# Set these before loading any numerical library, in this process only.
THREADS = ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"]
for key in THREADS:
    os.environ[key] = "1"

import networkx as nx
import numpy as np
import pandas as pd

from experiments.design import MASTER, METHODS, PRIMARY, REPEATS, cases, orders, seed, tolerances
from experiments.summary import summarize
from src.graphs import grounded_laplacian, make_graph, manufactured_system
from src.solvers import solve
from src.spectrum import spectrum


def environment():
    """Record portable metadata without account names, hostnames or absolute paths."""
    libraries = ("numpy", "scipy", "networkx", "pandas", "matplotlib")
    sources = [*Path("src").glob("*.py"), Path("experiments/protocol.md"),
               *(Path("experiments") / f"{name}.py" for name in ("run", "design", "summary"))]
    return dict(start_utc=datetime.now(timezone.utc).isoformat(),
                python=platform.python_version(), system=platform.system(),
                release=platform.mac_ver()[0] or platform.release(),
                architecture=platform.machine(), thread_requests={k: os.environ[k] for k in THREADS},
                versions={lib: version(lib) for lib in libraries},
                master_seed=MASTER, timed_repeats=REPEATS, primary_rtol=PRIMARY,
                source_sha256={str(f): hashlib.sha256(f.read_bytes()).hexdigest()
                               for f in sorted(sources)})


def benchmark(case):
    """Share inputs across methods, retaining only endpoints from timed solves."""
    start = perf_counter()
    graph, attempts = make_graph(case["family"], case["target"], p=case["p"],
                                 seed=case["graph_seed"])
    graph_s = perf_counter() - start
    start = perf_counter()
    matrix = grounded_laplacian(graph, 0)
    matrix_s = perf_counter() - start
    n = len(graph)
    rhs_seed = seed(4, n)
    start = perf_counter()
    truth, rhs = manufactured_system(matrix, rhs_seed)
    rhs_s = perf_counter() - start
    degrees = np.array([degree for _, degree in graph.degree()])
    meta = dict(**case, n=n, edges=graph.number_of_edges(), density=nx.density(graph),
                degree_cv=degrees.std() / degrees.mean(), anchor=0, nnz=matrix.nnz,
                rhs_seed=rhs_seed, maxiter=10*(n-1), graph_s=graph_s,
                matrix_s=matrix_s, rhs_s=rhs_s, rejected=max(0, len(attempts)-1))
    for attempt in attempts:
        attempt["case"] = case["case"]
    del graph

    runs, traces = [], []
    rng = np.random.default_rng(case["order_seed"])
    for rtol in rng.permutation(tolerances(case)):
        methods = METHODS if rtol == PRIMARY else METHODS[1:]
        for method in methods:
            solve(matrix, rhs, truth, method, rtol)  # Warm-up, excluded.
        for repeat, order in enumerate(orders(methods, rng), 1):
            for position, method in enumerate(order, 1):
                _, metrics, _ = solve(matrix, rhs, truth, method, rtol)
                runs.append(dict(case=case["case"], rtol=rtol, repeat=repeat,
                                 position=position, **metrics))
    for method in METHODS[1:]:
        _, final, history = solve(matrix, rhs, truth, method, PRIMARY, trace=True)
        for step, residual in enumerate(history):
            traces.append(dict(case=case["case"], method=method, rtol=PRIMARY,
                               iteration=step, relative_residual=residual,
                               final_status=final["status"]))
    start = perf_counter()
    meta.update(spectrum(matrix, case["family"], case["spectrum_seed"]))
    meta["spectrum_s"] = perf_counter() - start
    return meta, attempts, runs, traces


def main(out):
    """Write raw measurements, graph diagnostics and two levels of summaries."""
    out.mkdir(parents=True, exist_ok=True)
    if any(path.suffix in {".csv", ".json"} for path in out.iterdir()):
        raise FileExistsError(f"Choose an empty results directory instead of {out}")
    env = environment()
    inputs, draws, trials, traces = [], [], [], []
    design = cases()
    for i, case in enumerate(design, 1):
        print(f"{i:2}/{len(design)}  {case['case']}", flush=True)
        meta, attempts, runs, histories = benchmark(case)
        inputs.append(meta)
        draws.extend(attempts)
        trials.extend(runs)
        traces.extend(histories)
    graphs, raw = pd.DataFrame(inputs), pd.DataFrame(trials)
    graphs["graph_seed"] = graphs.graph_seed.astype("Int64")
    for col in ["iterations", "info"]:
        raw[col] = raw[col].astype("Int64")
    summary, cells = summarize(raw, graphs)
    tables = dict(graphs=graphs, draws=pd.DataFrame(draws), runs=raw,
                  traces=pd.DataFrame(traces), summary=summary, cells=cells)
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    env["end_utc"] = datetime.now(timezone.utc).isoformat()
    (out / "environment.json").write_text(json.dumps(env, indent=2) + "\n")
    print(raw.status.value_counts().to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("rerun/results"))
    main(parser.parse_args().out)
