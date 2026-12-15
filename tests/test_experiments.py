"""Experimental design and aggregation checks."""

import numpy as np
import pandas as pd

from experiments.design import METHODS, PRIMARY, REPEATS, cases, orders, tolerances
from experiments.summary import summarize


def test_design_and_order():
    design = cases()
    assert design == cases()
    assert len(design) == len({c["case"] for c in design}) == 74
    assert sum(len(tolerances(c)) > 1 for c in design) == 7
    assert len({c["graph_seed"] for c in design if c["family"] == "er"}) == 55
    for methods in [METHODS, METHODS[1:]]:
        schedule = orders(methods, np.random.default_rng(9))
        assert len(schedule) == REPEATS >= 5
        for position in zip(*schedule):
            for method in methods:
                assert position.count(method) == REPEATS // len(methods)


def test_failed_timings_excluded_and_cases_flagged():
    graphs = pd.DataFrame([dict(case="a", cell="path", family="path", target=4,
                                n=4, p=None, arm="size", density=.5, nnz=7,
                                kappa=16., scaled_kappa=14., degree_cv=.33)])
    rows = [dict(case="a", rtol=PRIMARY, method="cg", setup_s=0, solve_s=t, total_s=t,
                 iterations=3, relative_residual=r, relative_error=r, converged=r <= PRIMARY)
            for t, r in [(1., 0.), (3., 0.), (100., 1.)]]
    summary, cells = summarize(pd.DataFrame(rows), graphs)
    assert summary.loc[0, "total_s_median"] == 2
    assert summary.loc[0, "total_s_std"] == np.sqrt(2.)
    assert not cells.loc[0, "complete"]
    assert (cells.loc[0, "successes"], cells.loc[0, "attempts"]) == (2, 3)
    summary, cells = summarize(pd.DataFrame(rows[2:]), graphs)
    assert not cells.loc[0, "complete"] and pd.isna(summary.loc[0, "total_s_mean"])
