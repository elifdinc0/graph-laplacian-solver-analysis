"""Audit all case IDs, timings, histories, success flags and summary statistics."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.design import METHODS, PRIMARY, REPEATS, cases, orders, seed, tolerances
from experiments.summary import summarize


def read(folder, name):
    """Round-trip floating-point data and preserve blank direct solver counts."""
    frame = pd.read_csv(folder / f"{name}.csv")
    for key in ["info", "iterations", "graph_seed"]:
        if key in frame and name != "cells":
            frame[key] = frame[key].astype("Int64")
    return frame


def verify(folder):
    """Fail on missing trials and inconsistent data, even if averages look plausible."""
    env = json.loads((folder / "environment.json").read_text())
    for path, checksum in env["source_sha256"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == checksum, path
    graphs, runs, draws, traces = [read(folder, name) for name in
                                   ("graphs", "runs", "draws", "traces")]
    design = cases()
    assert graphs.case.tolist() == [row["case"] for row in design]
    assert set(draws.case) == set(graphs.loc[graphs.family == "er", "case"])
    assert not draws.draw_seed.duplicated().any()
    assert set(traces.case) == set(graphs.case)
    assert set(traces.method) == set(METHODS[1:])
    assert (traces.rtol == PRIMARY).all()
    assert (graphs.kappa >= 1).all() and (graphs.scaled_kappa >= 1).all()
    np.testing.assert_allclose(graphs.kappa, graphs.lambda_max / graphs.lambda_min)
    np.testing.assert_allclose(graphs.scaled_kappa, graphs.scaled_lambda_max / graphs.scaled_lambda_min)
    np.testing.assert_allclose(graphs.density, 2*graphs.edges / (graphs.n * (graphs.n-1)))
    keys = []
    for case, g in zip(design, graphs.itertuples()):
        assert g.n == (round(g.target**.5)**2 if g.family == "grid" else g.target)
        assert g.rhs_seed == seed(4, g.n) and g.anchor == 0
        if g.family == "er":
            log = draws.loc[draws.case == g.case]
            assert log.draw_seed.tolist() == list(range(g.graph_seed, g.graph_seed + len(log)))
            assert log.connected.tolist() == [False]*g.rejected + [True]
            assert log.edges.iloc[-1] == g.edges
        rng = np.random.default_rng(case["order_seed"])
        for rtol in rng.permutation(tolerances(case)):
            methods = METHODS if rtol == PRIMARY else METHODS[1:]
            for i, perm in enumerate(orders(methods, rng), 1):
                keys.extend((g.case, rtol, i, j, method) for j, method in enumerate(perm, 1))
    columns = ["case", "rtol", "repeat", "position", "method"]
    assert keys == list(runs[columns].itertuples(index=False, name=None))
    assert (runs.solve_s > 0).all() and (runs.setup_s >= 0).all()
    assert ((runs.setup_s > 0) == (runs.method == "jacobi")).all()
    np.testing.assert_allclose(runs.total_s, runs.solve_s + runs.setup_s, atol=1e-15)
    direct = runs.method == "direct"
    assert (runs.iterations.isna() == direct).all() and (runs["info"].isna() == direct).all()
    finite = np.isfinite(runs[["relative_residual", "relative_error"]]).all(axis=1)
    valid = finite & (runs.relative_residual <= runs.rtol) & (direct | (runs["info"] == 0))
    assert (valid == runs.converged).all() and ((runs.status == "ok") == valid).all()
    grouped = traces.groupby(["case", "method"])
    assert grouped.ngroups == 2*len(graphs)
    for (case_id, method), history in grouped:
        timed = runs.loc[(runs.case == case_id) & (runs.method == method) & (runs.rtol == PRIMARY)]
        assert history.iteration.tolist() == list(range(len(history)))
        assert history.relative_residual.iloc[0] == 1
        assert (timed.iterations == len(history)-1).all()
        assert (timed.status == history.final_status.iloc[-1]).all()
        np.testing.assert_allclose(timed.relative_residual, history.relative_residual.iloc[-1],
                                   atol=1e-14, rtol=1e-7)
    for name, expected in zip(["summary", "cells"], summarize(runs, graphs)):
        saved = read(folder, name)
        # CSV blanks decode as NaN. Normalize the in-memory nullable float columns.
        for col in expected.select_dtypes(include="floating"):
            expected[col] = expected[col].astype("float64")
        pd.testing.assert_frame_equal(saved, expected, check_dtype=False, check_exact=False,
                                      atol=1e-22, rtol=1e-12)
    print(f"Verified {len(graphs)} systems, {len(runs)} trials ({REPEATS} repeats), "
          f"{grouped.ngroups} traces. Failed trials: {(~runs.converged).sum()}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("results"))
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run verification without -O.")
    verify(args.folder)
